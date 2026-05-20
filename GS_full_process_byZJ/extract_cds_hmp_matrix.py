#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import random
import re
from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np


IUPAC = {
    "A": ("A", "A"),
    "C": ("C", "C"),
    "G": ("G", "G"),
    "T": ("T", "T"),
    "R": ("A", "G"),
    "Y": ("C", "T"),
    "S": ("G", "C"),
    "W": ("A", "T"),
    "K": ("G", "T"),
    "M": ("A", "C"),
    "N": None,
    "-": None,
    ".": None,
}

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


def normalize_chrom(value: str) -> str:
    value = str(value).strip()
    if not value:
        return value

    # Handle common chromosome naming styles:
    #   chr1 -> 1
    #   Gm01 / glyma.Wm82.gnm4.Gm01 -> 1
    #   01 -> 1
    lower = value.lower()
    if lower.startswith("chr"):
        value = value[3:]

    gm_match = re.search(r"gm0*(\d+)$", value, flags=re.IGNORECASE)
    if gm_match:
        return str(int(gm_match.group(1)))

    if re.fullmatch(r"0*\d+", value):
        return str(int(value))

    return value


def split_alleles(raw: str) -> list[str]:
    raw = str(raw).strip().upper()
    if not raw:
        return []
    parts = [p.strip() for p in re.split(r"[\/|,;]", raw) if p.strip()]
    return parts


def merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not intervals:
        return []
    intervals = sorted(intervals)
    merged = [list(intervals[0])]
    for start, end in intervals[1:]:
        if start <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [(s, e) for s, e in merged]


def load_cds_index(path: Path) -> dict[str, tuple[list[int], list[tuple[int, int]]]]:
    intervals_by_chrom: dict[str, list[tuple[int, int]]] = defaultdict(list)
    with path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        for row in reader:
            if not row or row[0].startswith("#"):
                continue
            if len(row) < 5:
                continue
            feature_type = row[2].strip()
            if feature_type != "CDS":
                continue
            chrom = normalize_chrom(row[0])
            try:
                start = int(row[3])
                end = int(row[4])
            except ValueError:
                continue
            if start > end:
                start, end = end, start
            intervals_by_chrom[chrom].append((start, end))

    index: dict[str, tuple[list[int], list[tuple[int, int]]]] = {}
    for chrom, intervals in intervals_by_chrom.items():
        merged = merge_intervals(intervals)
        starts = [s for s, _ in merged]
        index[chrom] = (starts, merged)
    return index


def cds_contains(index, chrom: str, pos: int) -> bool:
    item = index.get(chrom)
    if item is None:
        return False
    starts, intervals = item
    i = bisect_right(starts, pos) - 1
    if i < 0:
        return False
    start, end = intervals[i]
    return start <= pos <= end


def detect_columns(header: list[str]) -> dict[str, int]:
    lower = [h.strip().lower() for h in header]

    def pick(candidates: list[str], required: bool = True) -> int:
        for cand in candidates:
            if cand in lower:
                return lower.index(cand)
        if required:
            raise ValueError(f"Could not find required column from: {candidates}")
        return -1

    idx = {
        "id": pick(["rs#", "rs", "marker", "markerid", "id", "name"], required=False),
        "alleles": pick(["alleles", "allele"]),
        "chrom": pick(["chrom", "chr", "chromosome"]),
        "pos": pick(["pos", "position", "physicalposition", "bp"]),
        "qccode": pick(["qccode"], required=False),
        "panel": pick(["panellsid", "panelsid"], required=False),
    }

    if idx["qccode"] >= 0:
        sample_start = idx["qccode"] + 1
    elif idx["panel"] >= 0:
        sample_start = idx["panel"] + 1
    else:
        sample_start = 11 if len(header) > 11 else None
    if sample_start is None or sample_start >= len(header):
        raise ValueError(
            "Could not infer sample columns. Expected HapMap layout with metadata columns "
            "followed by sample columns."
        )
    idx["sample_start"] = sample_start
    return idx


def decode_call(raw: str) -> tuple[str, str] | None:
    raw = str(raw).strip().upper().replace(" ", "")
    if raw in MISSING_STRINGS:
        return None
    if raw in IUPAC:
        return IUPAC[raw]
    if "/" in raw or "|" in raw:
        parts = [p for p in re.split(r"[\/|]", raw) if p]
        if len(parts) != 2:
            return None
        return parts[0], parts[1]
    if len(raw) == 2 and all(ch in "ACGT" for ch in raw):
        return raw[0], raw[1]
    if len(raw) == 1 and raw in "ACGT":
        return raw, raw
    return None


def is_biallelic_snp(alleles_field: str) -> tuple[bool, tuple[str, str] | None]:
    alleles = [a for a in split_alleles(alleles_field) if a]
    if len(alleles) != 2:
        return False, None
    if any(len(a) != 1 or a not in "ACGT" for a in alleles):
        return False, None
    if alleles[0] == alleles[1]:
        return False, None
    return True, (alleles[0], alleles[1])


def make_unique_label(base: str, seen: Counter) -> str:
    seen[base] += 1
    if seen[base] == 1:
        return base
    return f"{base}__{seen[base]}"


def encode_marker_row(sample_calls: list[str], allele_pair: tuple[str, str]) -> tuple[np.ndarray, float, float] | None:
    allele_set = set(allele_pair)
    n_samples = len(sample_calls)
    vec = np.full(n_samples, -1, dtype=np.int8)

    allele_counts = Counter()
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
    if call_rate <= 0:
        return None

    maf = minor_allele_count / (2.0 * called)
    if maf > 0.5:
        maf = 1.0 - maf

    return vec, call_rate, maf


def block_random_thin(n_markers: int, block_size: int, seed: int) -> list[int]:
    if block_size <= 1:
        return list(range(n_markers))
    rng = random.Random(seed)
    keep: list[int] = []
    for start in range(0, n_markers, block_size):
        stop = min(start + block_size, n_markers)
        keep.append(rng.randrange(start, stop))
    return keep


def main() -> None:
    parser = argparse.ArgumentParser(description="Extract CDS variant feature matrix from HapMap data.")
    parser.add_argument("--hmp", required=True, help="Input HapMap file.")
    parser.add_argument("--gff", required=True, help="Genome annotation file in GFF3/GTF format.")
    parser.add_argument("--out-prefix", required=True, help="Output prefix.")
    parser.add_argument("--min-call-rate", type=float, default=0.90, help="Minimum call rate for a marker.")
    parser.add_argument("--min-maf", type=float, default=0.05, help="Minimum minor allele frequency.")
    parser.add_argument(
        "--thin-every",
        type=int,
        default=1,
        help="Randomly keep one marker from each block of this size, after CDS filtering.",
    )
    parser.add_argument("--seed", type=int, default=20260519, help="Random seed for thinning.")
    args = parser.parse_args()

    hmp_path = Path(args.hmp)
    gff_path = Path(args.gff)
    out_prefix = Path(args.out_prefix)

    cds_index = load_cds_index(gff_path)
    if not cds_index:
        raise RuntimeError("No CDS intervals were loaded from the annotation file.")

    marker_meta: list[dict[str, object]] = []
    marker_vectors: list[np.ndarray] = []
    sample_names: list[str] | None = None
    header_cols: dict[str, int] | None = None
    total_rows = 0
    cds_rows = 0
    retained_rows = 0

    with hmp_path.open("r", encoding="utf-8-sig", newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration as exc:
            raise RuntimeError("HapMap file is empty.") from exc

        header_cols = detect_columns(header)
        sample_start = header_cols["sample_start"]
        sample_names = header[sample_start:]
        if not sample_names:
            raise RuntimeError("No sample columns found in HapMap file.")

        seen_marker_ids = Counter()

        for row in reader:
            total_rows += 1
            if len(row) <= sample_start:
                continue
            chrom = normalize_chrom(row[header_cols["chrom"]])
            pos_raw = row[header_cols["pos"]].strip()
            if not pos_raw:
                continue
            try:
                pos = int(float(pos_raw))
            except ValueError:
                continue
            if not cds_contains(cds_index, chrom, pos):
                continue
            cds_rows += 1

            ok, allele_pair = is_biallelic_snp(row[header_cols["alleles"]])
            if not ok or allele_pair is None:
                continue

            sample_calls = row[sample_start:]
            encoded = encode_marker_row(sample_calls, allele_pair)
            if encoded is None:
                continue
            vec, call_rate, maf = encoded
            if call_rate < args.min_call_rate:
                continue
            if maf < args.min_maf:
                continue

            raw_id = row[header_cols["id"]] if header_cols["id"] >= 0 else ""
            base_id = str(raw_id).strip() or f"{chrom}:{pos}"
            marker_id = make_unique_label(base_id, seen_marker_ids)

            marker_meta.append(
                {
                    "marker_id": marker_id,
                    "chrom": chrom,
                    "pos": pos,
                    "alleles": f"{allele_pair[0]}/{allele_pair[1]}",
                    "call_rate": round(call_rate, 6),
                    "maf": round(maf, 6),
                }
            )
            marker_vectors.append(vec)
            retained_rows += 1

    if sample_names is None:
        raise RuntimeError("Failed to read sample names from HapMap file.")
    if not marker_vectors:
        raise RuntimeError("No CDS SNP markers passed the filters.")

    if args.thin_every > 1:
        keep_idx = block_random_thin(len(marker_vectors), args.thin_every, args.seed)
        marker_vectors = [marker_vectors[i] for i in keep_idx]
        marker_meta = [marker_meta[i] for i in keep_idx]

    matrix = np.column_stack(marker_vectors).astype(np.int8, copy=False)

    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    matrix_path = out_prefix.with_suffix(".cds_matrix.tsv")
    marker_path = out_prefix.with_suffix(".cds_markers.tsv")
    sample_path = out_prefix.with_suffix(".samples.tsv")
    log_path = out_prefix.with_suffix(".log.txt")

    with sample_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample_id"])
        for sample in sample_names:
            writer.writerow([sample])

    with marker_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["marker_id", "chrom", "pos", "alleles", "call_rate", "maf"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(marker_meta)

    with matrix_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample_id"] + [m["marker_id"] for m in marker_meta])
        for i, sample in enumerate(sample_names):
            row = [sample]
            for value in matrix[i, :]:
                row.append("NA" if value < 0 else str(int(value)))
            writer.writerow(row)

    log_lines = [
        f"hmp={hmp_path}",
        f"gff={gff_path}",
        f"total_rows={total_rows}",
        f"cds_rows={cds_rows}",
        f"retained_rows_before_thinning={retained_rows}",
        f"retained_rows_after_thinning={len(marker_meta)}",
        f"samples={len(sample_names)}",
        f"min_call_rate={args.min_call_rate}",
        f"min_maf={args.min_maf}",
        f"thin_every={args.thin_every}",
        f"seed={args.seed}",
        f"matrix={matrix_path}",
        f"markers={marker_path}",
        f"samples_file={sample_path}",
    ]
    log_path.write_text("\n".join(log_lines) + "\n", encoding="utf-8")

    print("CDS matrix extraction complete.")
    print(f"Matrix:  {matrix_path}")
    print(f"Markers: {marker_path}")
    print(f"Samples: {sample_path}")
    print(f"Log:     {log_path}")


if __name__ == "__main__":
    main()
