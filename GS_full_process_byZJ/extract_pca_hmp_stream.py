#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import re
import warnings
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


def prepare_block(block_calls: list[list[str]], block_targets: list[str]) -> np.ndarray | None:
    if not block_calls:
        return None

    calls = np.asarray(block_calls, dtype="U4")
    missing = np.isin(calls, tuple(MISSING_STRINGS))

    # HapMap genotype calls are typically two-character strings like AA/AG/TT.
    chars = calls.view("U1").reshape(calls.shape + (4,))
    first = chars[..., 0]
    second = chars[..., 1]
    targets = np.asarray(block_targets, dtype="U1")[:, None]

    dosage = (first == targets).astype(np.float32) + (second == targets).astype(np.float32)
    dosage[missing] = np.nan

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        means = np.nanmean(dosage, axis=1)
        sds = np.nanstd(dosage, axis=1, ddof=1)

    valid = np.isfinite(means) & np.isfinite(sds) & (sds > 0)
    if not np.any(valid):
        return None

    z = dosage[valid].copy()
    valid_means = means[valid][:, None]
    valid_sds = sds[valid][:, None]
    z = np.where(np.isnan(z), valid_means, z)
    z = (z - valid_means) / valid_sds
    return z


def main() -> None:
    parser = argparse.ArgumentParser(description="Extract PCA features from a HapMap genotype file.")
    parser.add_argument("--hmp", required=True, help="Input HapMap file.")
    parser.add_argument("--out-prefix", required=True, help="Output prefix.")
    parser.add_argument("--variance-cutoff", type=float, default=0.95, help="Cumulative variance cutoff.")
    parser.add_argument("--block-size", type=int, default=2000, help="Number of markers to process per block.")
    args = parser.parse_args()

    hmp_path = Path(args.hmp)
    out_prefix = Path(args.out_prefix)

    total_rows = 0
    biallelic_rows = 0
    used_markers = 0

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
            raise RuntimeError("No sample columns found in HapMap file.")

        n_samples = len(sample_names)
        gram = np.zeros((n_samples, n_samples), dtype=np.float64)
        block_calls: list[list[str]] = []
        block_targets: list[str] = []

        def flush_block() -> None:
            nonlocal used_markers
            z = prepare_block(block_calls, block_targets)
            block_calls.clear()
            block_targets.clear()
            if z is None:
                return
            gram[:] += z.T @ z
            used_markers += z.shape[0]

        for row in reader:
            total_rows += 1
            if len(row) <= sample_start:
                continue
            ok, allele_pair = is_biallelic_snp(row[1])
            if not ok or allele_pair is None:
                continue
            biallelic_rows += 1
            block_calls.append(row[sample_start:])
            block_targets.append(allele_pair[1])
            if len(block_calls) >= args.block_size:
                flush_block()

        flush_block()

    if used_markers == 0:
        raise RuntimeError("No polymorphic markers were available for PCA.")

    eigvals, eigvecs = np.linalg.eigh(gram)
    order = np.argsort(eigvals)[::-1]
    eigvals = np.maximum(eigvals[order], 0.0)
    eigvecs = eigvecs[:, order]

    total_var = eigvals.sum()
    if total_var <= 0:
        raise RuntimeError("PCA failed because the total variance is not positive.")

    var_ratio = eigvals / total_var
    cum_var = np.cumsum(var_ratio)
    k = int(np.searchsorted(cum_var, args.variance_cutoff) + 1)
    k = max(1, min(k, len(eigvals)))

    scores = eigvecs[:, :k] * np.sqrt(eigvals[:k])
    pc_names = [f"PC{i}" for i in range(1, k + 1)]

    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    feat_path = out_prefix.with_suffix(".pca95_features.tsv")
    var_path = out_prefix.with_suffix(".pca_variance_profile.tsv")
    log_path = out_prefix.with_suffix(".log.txt")

    with feat_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["genotype"] + pc_names)
        for i, sample in enumerate(sample_names):
            writer.writerow([sample] + [f"{x:.8f}" for x in scores[i, :]])

    with var_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(["PC", "Variance_Explained", "Cumulative_Variance"])
        for i in range(len(eigvals)):
            writer.writerow([f"PC{i+1}", f"{var_ratio[i]:.10f}", f"{cum_var[i]:.10f}"])

    log_lines = [
        f"hmp={hmp_path}",
        f"total_rows={total_rows}",
        f"biallelic_rows={biallelic_rows}",
        f"markers_used_for_pca={used_markers}",
        f"samples={n_samples}",
        f"variance_cutoff={args.variance_cutoff}",
        f"pcs_selected={k}",
        f"cumulative_variance={cum_var[k-1]:.10f}",
        f"block_size={args.block_size}",
        f"features={feat_path}",
        f"variance_profile={var_path}",
    ]
    log_path.write_text("\n".join(log_lines) + "\n", encoding="utf-8")

    print("PCA feature extraction complete.")
    print(f"Features: {feat_path}")
    print(f"Variance: {var_path}")
    print(f"Log:      {log_path}")
    print(f"Selected PCs: {k}")
    print(f"Cumulative variance: {cum_var[k-1]:.6f}")


if __name__ == "__main__":
    main()
