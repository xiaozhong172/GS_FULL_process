#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import re
import warnings
from collections import Counter
from pathlib import Path

import numpy as np


MISSING_STRINGS = {
    "",
    "NA",
    "NN",
    "N/N",
    "N|N",
    "./.",
    ".",
    "--",
    "??",
    "N",
}


def split_alleles(raw: str) -> list[str]:
    raw = str(raw).strip().upper()
    if not raw:
        return []
    return [p.strip() for p in re.split(r"[\/|,;]", raw) if p.strip()]


def is_biallelic_snp(alleles_field: str) -> tuple[bool, tuple[str, str] | None]:
    alleles = [a for a in split_alleles(alleles_field) if a]
    if len(alleles) != 2:
        return False, None
    if any(len(a) != 1 or a not in "ACGT" for a in alleles):
        return False, None
    if alleles[0] == alleles[1]:
        return False, None
    return True, (alleles[0], alleles[1])


def decode_call(raw: str) -> tuple[str, str] | None:
    raw = str(raw).strip().upper().replace(" ", "")
    if raw in MISSING_STRINGS:
        return None
    if raw in {"A", "C", "G", "T"}:
        return raw, raw
    if "/" in raw or "|" in raw:
        parts = [p for p in re.split(r"[\/|]", raw) if p]
        if len(parts) != 2:
            return None
        return parts[0], parts[1]
    if len(raw) == 2 and all(ch in "ACGT" for ch in raw):
        return raw[0], raw[1]
    return None


def encode_marker_row(sample_calls: list[str], allele_pair: tuple[str, str]) -> tuple[np.ndarray, float, float, str] | None:
    allele_set = set(allele_pair)
    n_samples = len(sample_calls)
    vec = np.full(n_samples, -1, dtype=np.int16)

    allele_counts: Counter[str] = Counter()
    parsed_calls: list[tuple[str, str] | None] = []
    for call in sample_calls:
        pair = decode_call(call)
        if pair is None:
            parsed_calls.append(None)
            continue
        a, b = pair[0].upper(), pair[1].upper()
        if a not in allele_set or b not in allele_set:
            parsed_calls.append(None)
            continue
        allele_counts[a] += 1
        allele_counts[b] += 1
        parsed_calls.append((a, b))

    if len(allele_counts) < 2:
        return None

    major_minor = allele_counts.most_common(2)
    if len(major_minor) < 2:
        return None
    major = major_minor[0][0]
    minor = major_minor[1][0]

    called = 0
    minor_allele_count = 0
    for i, pair in enumerate(parsed_calls):
        if pair is None:
            continue
        a, b = pair
        if a == major and b == major:
            vec[i] = 0
        elif (a == major and b == minor) or (a == minor and b == major):
            vec[i] = 1
        elif a == minor and b == minor:
            vec[i] = 2
        else:
            continue
        called += 1
        minor_allele_count += int(vec[i])

    if called == 0:
        return None

    call_rate = called / n_samples
    maf = minor_allele_count / (2.0 * called)
    if maf > 0.5:
        maf = 1.0 - maf

    return vec, call_rate, maf, f"{major}/{minor}"


def canonical(text: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", str(text).strip().lower())


def read_clean_results(path: Path) -> list[dict[str, object]]:
    return read_clean_results_with_filter(path, method_filter={"mrmlm"})


def read_clean_results_with_filter(
    path: Path,
    method_filter: set[str] | None,
) -> list[dict[str, object]]:
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames is None:
            raise RuntimeError("GWAS result file is empty or missing a header.")

        rows: list[dict[str, object]] = []
        for raw in reader:
            row = {canonical(k): v for k, v in raw.items()}
            if not row:
                continue
            method = str(row.get("method", "")).strip()
            if method_filter is not None and method.lower() not in method_filter:
                continue

            snp = str(row.get("snp", "")).strip()
            if not snp:
                continue

            try:
                log10p = float(row.get("log10p", "nan"))
            except ValueError:
                continue
            if not np.isfinite(log10p):
                continue

            try:
                position = int(float(row.get("position", "nan")))
            except ValueError:
                position = -1

            rec = {
                "Trait_ID": str(row.get("traitid", "")).strip(),
                "Trait_name": str(row.get("traitname", "")).strip(),
                "Method": method,
                "SNP": snp,
                "Chromosome": str(row.get("chromosome", row.get("chrom", ""))).strip(),
                "Position": position,
                "QTN_effect": row.get("qtneffect", ""),
                "LOD_score": row.get("lodscore", ""),
                "LOG10P": log10p,
                "P": 10 ** (-log10p),
                "r2_pct": row.get("r2pct", row.get("r2", "")),
                "MAF": row.get("maf", ""),
                "Genotype_code1": row.get("genotypeforcode1", row.get("genotypeforcode1", "")),
                "Var_error": row.get("varerror", ""),
                "Var_phen_total": row.get("varphenotal", row.get("varphen_total", row.get("varphentotal", ""))),
            }
            rows.append(rec)

    if not rows:
        raise RuntimeError("No mrMLM rows were found in the cleaned result file.")

    best_by_snp: dict[str, dict[str, object]] = {}
    for rec in rows:
        snp = str(rec["SNP"])
        prev = best_by_snp.get(snp)
        if prev is None or float(rec["LOG10P"]) > float(prev["LOG10P"]):
            best_by_snp[snp] = rec

    return list(best_by_snp.values())


def chrom_sort_key(value: object) -> tuple[int, object]:
    text = str(value).strip()
    try:
        return (0, int(float(text)))
    except ValueError:
        return (1, text)


def threshold_label(threshold: float) -> str:
    text = f"{threshold:g}"
    return f"thr{text.replace('.', '_')}"


def write_tsv(path: Path, header: list[str], rows: list[list[object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not intervals:
        return []
    ordered = sorted((int(start), int(end)) for start, end in intervals if int(end) >= int(start))
    if not ordered:
        return []
    merged: list[list[int]] = [list(ordered[0])]
    for start, end in ordered[1:]:
        if start <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [(start, end) for start, end in merged]


def build_window_index(records: list[dict[str, object]], flank_bp: int) -> dict[str, list[tuple[int, int]]]:
    intervals_by_chrom: dict[str, list[tuple[int, int]]] = {}
    for rec in records:
        chrom = str(rec["Chromosome"]).strip()
        if not chrom:
            continue
        try:
            pos = int(float(rec["Position"]))
        except (TypeError, ValueError):
            continue
        if pos <= 0:
            continue
        start = max(1, pos - flank_bp)
        end = pos + flank_bp
        intervals_by_chrom.setdefault(chrom, []).append((start, end))

    for chrom, intervals in list(intervals_by_chrom.items()):
        intervals_by_chrom[chrom] = merge_intervals(intervals)
    return intervals_by_chrom


def position_in_intervals(position: int, intervals: list[tuple[int, int]]) -> bool:
    if not intervals:
        return False
    left = 0
    right = len(intervals) - 1
    while left <= right:
        mid = (left + right) // 2
        start, end = intervals[mid]
        if position < start:
            right = mid - 1
        elif position > end:
            left = mid + 1
        else:
            return True
    return False


def main() -> None:
    parser = argparse.ArgumentParser(description="Extract mrMLM threshold GWAS features from HapMap genotypes.")
    parser.add_argument("--hmp", required=True, help="Input HapMap genotype file.")
    parser.add_argument("--results", required=True, help="Cleaned mrMLM result TSV.")
    parser.add_argument("--out-dir", required=True, help="Output directory.")
    parser.add_argument("--thresholds", default="3,3.5,4,4.5,5", help="Comma-separated -log10(P) thresholds.")
    parser.add_argument(
        "--flank-bp",
        type=int,
        default=0,
        help="If >0, include all markers within +/- flank-bp of each QTL candidate.",
    )
    parser.add_argument(
        "--method-filter",
        default="mrMLM",
        help="Comma-separated method names to keep, or ALL to keep every method.",
    )
    args = parser.parse_args()

    hmp_path = Path(args.hmp)
    results_path = Path(args.results)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    thresholds = sorted(float(x) for x in args.thresholds.split(",") if x.strip())
    if not thresholds:
        raise RuntimeError("No thresholds were provided.")

    method_filter_raw = str(args.method_filter).strip()
    if not method_filter_raw or method_filter_raw.lower() in {"all", "*", "any"}:
        method_filter = None
    else:
        method_filter = {x.strip().lower() for x in method_filter_raw.split(",") if x.strip()}

    records = read_clean_results_with_filter(results_path, method_filter)
    min_threshold = thresholds[0]
    candidate_records = [rec for rec in records if float(rec["LOG10P"]) > min_threshold]
    candidate_records.sort(
        key=lambda rec: (
            -float(rec["LOG10P"]),
            chrom_sort_key(rec["Chromosome"]),
            int(rec["Position"]),
            str(rec["SNP"]),
        )
    )

    flank_bp = max(0, int(args.flank_bp))
    summary_rows: list[list[object]] = []

    if flank_bp > 0:
        threshold_records: list[tuple[float, list[dict[str, object]], dict[str, list[tuple[int, int]]]]] = []
        for thr in thresholds:
            thr_records = [rec for rec in records if float(rec["LOG10P"]) > thr]
            thr_records.sort(
                key=lambda rec: (
                    -float(rec["LOG10P"]),
                    chrom_sort_key(rec["Chromosome"]),
                    int(rec["Position"]),
                    str(rec["SNP"]),
                )
            )
            window_index = build_window_index(thr_records, flank_bp)
            threshold_records.append((thr, thr_records, window_index))

        sample_names: list[str] | None = None
        threshold_marker_rows: dict[float, list[list[object]]] = {thr: [] for thr in thresholds}
        threshold_marker_ids: dict[float, list[str]] = {thr: [] for thr in thresholds}
        threshold_geno_vectors: dict[float, list[np.ndarray]] = {thr: [] for thr in thresholds}
        threshold_seen: dict[float, set[str]] = {thr: set() for thr in thresholds}

        with hmp_path.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.reader(fh, delimiter="\t")
            try:
                header = next(reader)
            except StopIteration as exc:
                raise RuntimeError("HapMap file is empty.") from exc

            if len(header) < 12:
                raise RuntimeError("Unexpected HapMap format: not enough columns.")

            sample_start = 11
            sample_names = header[sample_start:]
            if not sample_names:
                raise RuntimeError("No sample columns were found in the HapMap file.")

            total_rows = 0
            matched_rows = 0
            duplicates = 0
            for row in reader:
                total_rows += 1
                if len(row) <= sample_start:
                    continue
                snp = str(row[0]).strip()
                if not snp:
                    continue
                chrom = str(row[2]).strip() if len(row) > 2 else ""
                try:
                    pos = int(float(row[3]))
                except (TypeError, ValueError):
                    continue
                matching_thresholds: list[float] = []
                for thr, _, window_index in threshold_records:
                    intervals = window_index.get(chrom)
                    if intervals is not None and position_in_intervals(pos, intervals):
                        matching_thresholds.append(thr)
                if not matching_thresholds:
                    continue

                ok, allele_pair = is_biallelic_snp(row[1] if len(row) > 1 else "")
                if not ok or allele_pair is None:
                    continue
                encoded = encode_marker_row(row[sample_start:], allele_pair)
                if encoded is None:
                    continue
                vec, call_rate, maf, coding_alleles = encoded
                matched_rows += 1

                for thr in matching_thresholds:
                    if snp in threshold_seen[thr]:
                        duplicates += 1
                        continue
                    threshold_seen[thr].add(snp)
                    threshold_marker_ids[thr].append(snp)
                    threshold_geno_vectors[thr].append(vec)
                    threshold_marker_rows[thr].append(
                        [
                            snp,
                            chrom,
                            pos,
                            row[1] if len(row) > 1 else "",
                            coding_alleles,
                            call_rate,
                            maf,
                        ]
                    )

        if sample_names is None:
            raise RuntimeError("Failed to read HapMap sample names.")

        for thr, thr_records, _ in threshold_records:
            label = threshold_label(thr)
            qtl_path = out_dir / f"GWAS_{label}_QTL_candidates.tsv"
            marker_path = out_dir / f"GWAS_{label}_markers.tsv"
            feature_path = out_dir / f"GWAS_{label}_features.tsv"

            qtl_rows = [
                [
                    rec["Trait_ID"],
                    rec["Trait_name"],
                    rec["Method"],
                    rec["SNP"],
                    rec["Chromosome"],
                    rec["Position"],
                    rec["QTN_effect"],
                    rec["LOD_score"],
                    rec["LOG10P"],
                    rec["P"],
                    rec["r2_pct"],
                    rec["MAF"],
                    rec["Genotype_code1"],
                    rec["Var_error"],
                    rec["Var_phen_total"],
                ]
                for rec in thr_records
            ]
            write_tsv(
                qtl_path,
                [
                    "Trait_ID",
                    "Trait_name",
                    "Method",
                    "SNP",
                    "Chromosome",
                    "Position",
                    "QTN_effect",
                    "LOD_score",
                    "LOG10P",
                    "P",
                    "r2_pct",
                    "MAF",
                    "Genotype_code1",
                    "Var_error",
                    "Var_phen_total",
                ],
                qtl_rows,
            )

            marker_rows = threshold_marker_rows[thr]
            write_tsv(
                marker_path,
                ["SNP", "Chromosome", "Position", "Alleles", "Coding_alleles", "CallRate", "MAF"],
                marker_rows,
            )

            geno_vectors = threshold_geno_vectors[thr]
            marker_ids = threshold_marker_ids[thr]
            if geno_vectors:
                matrix = np.column_stack(geno_vectors)
                feature_rows = []
                for i, sample in enumerate(sample_names):
                    row_out = [sample]
                    for value in matrix[i, :]:
                        row_out.append("NA" if value < 0 else str(int(value)))
                    feature_rows.append(row_out)
            else:
                feature_rows = [[sample] for sample in sample_names]

            write_tsv(feature_path, ["sample_id"] + marker_ids, feature_rows)

            top_marker = str(thr_records[0]["SNP"]) if thr_records else ""
            top_log10p = float(thr_records[0]["LOG10P"]) if thr_records else float("nan")
            summary_rows.append(
                [
                    thr,
                    len(thr_records),
                    len(marker_rows),
                    top_marker,
                    top_log10p if np.isfinite(top_log10p) else "",
                ]
            )

        summary_path = out_dir / "GWAS_threshold_summary.tsv"
        write_tsv(
            summary_path,
            ["threshold", "n_qtl_candidates", "n_region_markers", "top_marker", "top_log10P"],
            summary_rows,
        )

        print("mrMLM feature extraction complete.")
        print(f"Results: {results_path}")
        print(f"HapMap: {hmp_path}")
        print(f"Thresholds: {', '.join(str(x) for x in thresholds)}")
        print(f"Window flank (bp): {flank_bp}")
        print(f"Total HapMap rows scanned: {total_rows}")
        print(f"Matched HapMap rows: {matched_rows}")
        print(f"Duplicate marker hits skipped: {duplicates}")
        print(f"Output directory: {out_dir}")
        return

    wanted_snps = {str(rec["SNP"]) for rec in candidate_records}

    sample_names: list[str] | None = None
    rows_by_snp: dict[str, list[str]] = {}
    duplicates = 0
    total_rows = 0

    with hmp_path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration as exc:
            raise RuntimeError("HapMap file is empty.") from exc

        if len(header) < 12:
            raise RuntimeError("Unexpected HapMap format: not enough columns.")

        sample_start = 11
        sample_names = header[sample_start:]
        if not sample_names:
            raise RuntimeError("No sample columns were found in the HapMap file.")

        for row in reader:
            total_rows += 1
            if len(row) <= sample_start:
                continue
            snp = str(row[0]).strip()
            if not snp or snp not in wanted_snps:
                continue
            if snp in rows_by_snp:
                duplicates += 1
                continue
            rows_by_snp[snp] = row

    if sample_names is None:
        raise RuntimeError("Failed to read HapMap sample names.")

    for thr in thresholds:
        label = threshold_label(thr)
        thr_records = [rec for rec in candidate_records if float(rec["LOG10P"]) > thr]
        thr_records.sort(
            key=lambda rec: (
                -float(rec["LOG10P"]),
                chrom_sort_key(rec["Chromosome"]),
                int(rec["Position"]),
                str(rec["SNP"]),
            )
        )

        marker_rows: list[list[object]] = []
        marker_ids: list[str] = []
        geno_vectors: list[np.ndarray] = []

        for rec in thr_records:
            snp = str(rec["SNP"])
            row = rows_by_snp.get(snp)
            if row is None:
                continue
            ok, allele_pair = is_biallelic_snp(row[1] if len(row) > 1 else "")
            if not ok or allele_pair is None:
                continue
            encoded = encode_marker_row(row[sample_start:], allele_pair)
            if encoded is None:
                continue
            vec, call_rate, maf, coding_alleles = encoded
            marker_rows.append(
                [
                    rec["SNP"],
                    rec["Chromosome"],
                    rec["Position"],
                    rec["Method"],
                    rec["QTN_effect"],
                    rec["LOD_score"],
                    rec["LOG10P"],
                    rec["P"],
                    row[1] if len(row) > 1 else "",
                    coding_alleles,
                    call_rate,
                    maf,
                ]
            )
            marker_ids.append(snp)
            geno_vectors.append(vec)

        marker_path = out_dir / f"GWAS_{label}_markers.tsv"
        feature_path = out_dir / f"GWAS_{label}_features.tsv"

        write_tsv(
            marker_path,
            [
                "SNP",
                "Chromosome",
                "Position",
                "Method",
                "QTN_effect",
                "LOD_score",
                "LOG10P",
                "P",
                "Alleles",
                "Coding_alleles",
                "CallRate",
                "MAF",
            ],
            marker_rows,
        )

        if geno_vectors:
            matrix = np.column_stack(geno_vectors)
            feature_rows = []
            for i, sample in enumerate(sample_names):
                row_out = [sample]
                for value in matrix[i, :]:
                    row_out.append("NA" if value < 0 else str(int(value)))
                feature_rows.append(row_out)
        else:
            feature_rows = [[sample] for sample in sample_names]

        feature_header = ["sample_id"] + marker_ids
        write_tsv(feature_path, feature_header, feature_rows)

        top_marker = str(marker_rows[0][0]) if marker_rows else ""
        top_log10p = float(marker_rows[0][6]) if marker_rows else float("nan")
        summary_rows.append([thr, len(marker_rows), top_marker, top_log10p if np.isfinite(top_log10p) else ""])

    summary_path = out_dir / "GWAS_threshold_summary.tsv"
    write_tsv(summary_path, ["threshold", "n_markers", "top_marker", "top_log10P"], summary_rows)

    print("mrMLM feature extraction complete.")
    print(f"Results: {results_path}")
    print(f"HapMap: {hmp_path}")
    print(f"Thresholds: {', '.join(str(x) for x in thresholds)}")
    print(f"Union candidate markers scanned: {len(rows_by_snp)}")
    print(f"Duplicate marker rows skipped during scan: {duplicates}")
    print(f"Output directory: {out_dir}")


if __name__ == "__main__":
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        main()
