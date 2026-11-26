#!/usr/bin/env python3
"""
Replicate methylKit filtering (lo.count = 10, hi.perc = 98, present in all 6 samples)
on strand-merged Bismark .cov files and compute:
  1. Exact count of unified, tested CpG loci and per-sample methylation summaries
  2. Sample-by-sample Pearson correlation matrix (for Ward hierarchical clustering)
  3. PCA scores and variance explained across all unified CpG loci (matching
     methylKit::PCASamples / prcomp on the methylation percent matrix)

Usage:
  python3 scripts/compute_pca_qc.py --cov-dir /path/to/cov --outdir data/
"""

import argparse
import os
import numpy as np
import pandas as pd


SAMPLES = ["LCo_BSr1", "LCo_BSr2", "LCo_BSr3", "LYa_BSr1", "LYa_BSr2", "LYa_BSr3"]
POPS = ["Cochamó", "Cochamó", "Cochamó", "Yaldad", "Yaldad", "Yaldad"]


def load_filtered_cov(path, lo_count=10, hi_perc=98.0):
    """Load Bismark .cov file and filter to lo_count <= cov <= hi_perc quantile."""
    df = pd.read_csv(
        path,
        sep="\t",
        header=None,
        names=["chr", "start", "end", "pct", "meth", "unmeth"],
        usecols=["chr", "start", "pct", "meth", "unmeth"],
        dtype={"chr": "category", "start": np.int32, "pct": np.float32, "meth": np.int32, "unmeth": np.int32},
    )
    cov = df["meth"].values + df["unmeth"].values
    # methylKit filterByCoverage computes hi.perc quantile on loci with coverage >= mincov (2)
    valid_min = cov >= 2
    hi_thresh = np.quantile(cov[valid_min], hi_perc / 100.0)
    keep = (cov >= lo_count) & (cov <= hi_thresh)
    df = df.loc[keep, ["chr", "start", "pct"]].copy()
    return df, int(valid_min.sum()), float(hi_thresh), int(keep.sum())


def main():
    parser = argparse.ArgumentParser(description="Compute PCA & clustering QC from Bismark .cov files.")
    parser.add_argument("--cov-dir", required=True)
    parser.add_argument("--outdir", default="data")
    args = parser.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    dfs = {}
    stats = []
    for s, pop in zip(SAMPLES, POPS):
        candidates = [
            os.path.join(args.cov_dir, f"{s}.cov.gz"),
            os.path.join(args.cov_dir, f"{s}.cov"),
            os.path.join(args.cov_dir, f"{s}.CpG_report.merged_CpG_evidence.cov"),
        ]
        path = next((p for p in candidates if os.path.exists(p)), candidates[0])
        print(f"Loading {s} from {path}...", flush=True)
        df, n_min2, hi_t, n_keep = load_filtered_cov(path)
        dfs[s] = df
        stats.append({
            "Sample": s,
            "Population": pop,
            "cpgs_cov_ge2": n_min2,
            "hi_perc98_cutoff": round(hi_t, 1),
            "cpgs_filtered": n_keep,
        })
        print(f"  cov>=2: {n_min2:,} | p98 cutoff: {hi_t:.1f} | retained (10..p98): {n_keep:,}", flush=True)

    # Inner join across all 6 samples (min.per.group = 3L in methylKit)
    print("Unifying CpG loci present in all 6 samples...", flush=True)
    merged = dfs[SAMPLES[0]].rename(columns={"pct": SAMPLES[0]})
    for s in SAMPLES[1:]:
        merged = merged.merge(
            dfs[s].rename(columns={"pct": s}),
            on=["chr", "start"],
            how="inner",
        )
    n_unified = len(merged)
    print(f"Unified CpG loci across all 6 samples: {n_unified:,}", flush=True)

    # Methylation matrix: loci x samples
    mat = merged[SAMPLES].to_numpy(dtype=np.float64)

    # Drop zero-variance loci for PCA (standard in methylKit::PCASamples)
    row_sd = mat.std(axis=1)
    nonzero = row_sd > 0
    mat_var = mat[nonzero]
    print(f"Loci with non-zero variance for PCA: {mat_var.shape[0]:,}", flush=True)

    # 1. Sample correlation matrix (Pearson) across unified loci
    corr = np.corrcoef(mat, rowvar=False)
    corr_df = pd.DataFrame(corr, index=SAMPLES, columns=SAMPLES)
    corr_df.insert(0, "Sample", SAMPLES)
    corr_df.to_csv(os.path.join(args.outdir, "sample_correlation_matrix.tsv"), sep="\t", index=False)
    print("\nPearson correlation matrix:")
    print(corr_df.to_string(index=False))

    # 2. PCA on samples (center each CpG across samples; SVD on n_samples x n_loci)
    # Center columns (CpGs) of X (6 x N)
    X = mat_var.T  # shape: (6, N_var)
    X_centered = X - X.mean(axis=0, keepdims=True)
    U, S, _ = np.linalg.svd(X_centered, full_matrices=False)
    scores = U * S  # (6, 6)
    var_exp = (S ** 2) / np.sum(S ** 2) * 100.0

    pca_df = pd.DataFrame({
        "Sample": SAMPLES,
        "Population": POPS,
        "PC1": scores[:, 0],
        "PC2": scores[:, 1],
        "PC3": scores[:, 2],
        "PC4": scores[:, 3],
        "PC5": scores[:, 4],
        "PC1_var_pct": round(float(var_exp[0]), 2),
        "PC2_var_pct": round(float(var_exp[1]), 2),
        "PC3_var_pct": round(float(var_exp[2]), 2),
        "n_unified_cpgs": n_unified,
        "n_var_cpgs": int(mat_var.shape[0]),
    })
    pca_df.to_csv(os.path.join(args.outdir, "pca_scores.tsv"), sep="\t", index=False)

    # Save filtering summary
    stats_df = pd.DataFrame(stats)
    stats_df["unified_cpgs"] = n_unified
    stats_df["mean_meth_unified_pct"] = [round(float(mat[:, i].mean()), 2) for i in range(len(SAMPLES))]
    stats_df.to_csv(os.path.join(args.outdir, "tested_cpg_summary.tsv"), sep="\t", index=False)

    print("\nPCA variance explained (%):", [round(float(v), 2) for v in var_exp[:5]])
    print(pca_df[["Sample", "Population", "PC1", "PC2", "PC3"]].to_string(index=False))


if __name__ == "__main__":
    main()
