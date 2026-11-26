#!/usr/bin/env python3
"""
Reproducible genomic feature overlap and background-controlled functional enrichment
analysis for Mytilus chilensis DMLs.

Fixes applied over preliminary scripts:
  1. Normalizes GFF3 chromosome typo ('Chrormosome_9' -> 'Chromosome_9') so all 14
     chromosomes (1,118 DMLs) are included.
  2. Filters out full-gene-span NR 'CDS' annotations in INCAR_Mch_V1.gff3 and assigns
     each DML to a mutually exclusive genomic compartment:
       Exon (EVM/.) > Intron > Promoter (2 kb upstream of TSS) > ncRNA > Intergenic
  3. Normalizes DML counts by chromosome length (DMLs per Mb) using the .fai index.
  4. Tests genomic compartment enrichment against genome-wide base-pair proportions.
  5. Extracts true KEGG pathway IDs ('ko' column, e.g., ko00710) rather than Crassostrea
     gigas gene IDs ('crg:' in KEGG_des), and runs one-sided Fisher's exact enrichment
     tests with Benjamini-Hochberg FDR correction against the full annotated gene
     background (and checks for gene-length bias).

Usage:
  python3 scripts/reanalyze_dmls.py \
      --dml data/DML.txt \
      --gff3 /path/to/INCAR_Mch_V1.gff3 \
      --fai /path/to/MchilensisGenomeV1.fa.fai \
      --annotation /path/to/General.Annotation_Mch.txt \
      --outdir data/
"""

import argparse
import bisect
import os
import re
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu

try:
    from scipy.stats import binomtest as _binomtest

    def binom_pvalue(k, n, p):
        return _binomtest(k, n, p).pvalue
except ImportError:
    from scipy.stats import binom_test as _binom_test

    def binom_pvalue(k, n, p):
        return float(_binom_test(k, n, p))


def merge_intervals(iv_list):
    if not iv_list:
        return []
    iv_list = sorted(iv_list)
    merged = [list(iv_list[0])]
    for s, e in iv_list[1:]:
        if s <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], e)
        else:
            merged.append([s, e])
    return [(s, e) for s, e in merged]


def total_bp(merged):
    return sum(e - s + 1 for s, e in merged)


def overlaps_merged(merged, starts, s, e):
    if not merged:
        return False
    idx = bisect.bisect_right(starts, e) - 1
    return idx >= 0 and merged[idx][1] >= s


def bh_adjust(pvals):
    pvals = np.asarray(pvals, dtype=float)
    n = len(pvals)
    if n == 0:
        return pvals
    order = np.argsort(pvals)
    ranked = pvals[order]
    adj = ranked * n / np.arange(1, n + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    out = np.empty(n)
    out[order] = adj
    return out


def main():
    parser = argparse.ArgumentParser(description="Re-analyze M. chilensis DMLs with Chr9 fix and enrichment tests.")
    parser.add_argument("--dml", default="data/DML.txt")
    parser.add_argument("--gff3", required=True)
    parser.add_argument("--fai", required=True)
    parser.add_argument("--annotation", required=True)
    parser.add_argument("--outdir", default="data")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    dml_df = pd.read_csv(args.dml, sep="\t")
    fai_df = pd.read_csv(
        args.fai, sep="\t", names=["chr", "length", "offset", "line_bases", "line_bytes"]
    )
    chr_len = dict(zip(fai_df["chr"], fai_df["length"]))
    total_genome_bp = int(fai_df["length"].sum())
    print(f"Genome: {total_genome_bp:,} bp ({total_genome_bp/1e9:.3f} Gb), {len(chr_len)} chromosomes")

    # 1. Parse GFF3 with Chrormosome_9 -> Chromosome_9 fix
    genes = defaultdict(list)
    exons = defaultdict(list)
    promoters = defaultdict(list)
    ncrnas = defaultdict(list)
    gene_lengths = {}
    gene_meta = {}
    ncrna_types = {"miRNA", "rRNA", "tRNA", "snRNA", "snoRNA", "Srna", "Trna_pseudogene"}

    with open(args.gff3) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            chrom, source, ftype, s, e, score, strand, phase, attrs = parts
            chrom = re.sub(r"^[Cc]hr[a-z]*_?(\d+)$", r"Chromosome_\1", chrom)
            s, e = int(s), int(e)
            if ftype == "Gene" and source == "EVM":
                m_id = re.search(r"ID=([^;]+)", attrs)
                m_name = re.search(r"Name=([^;]+)", attrs)
                gid = m_name.group(1) if m_name else (m_id.group(1) if m_id else "")
                genes[chrom].append((s, e, strand, gid))
                gene_lengths[gid] = e - s + 1
                gene_meta[gid] = (chrom, s, e, strand)
                if strand == "+":
                    ps, pe = max(1, s - 2000), max(1, s - 1)
                else:
                    ps, pe = e + 1, min(chr_len.get(chrom, e + 2000), e + 2000)
                promoters[chrom].append((ps, pe, gid))
            elif ftype == "Exon" and source in ("EVM", "."):
                exons[chrom].append((s, e))
            elif ftype in ncrna_types:
                ncrnas[chrom].append((s, e))

    merged_exons, merged_genes, merged_proms, merged_ncrnas = {}, {}, {}, {}
    exon_starts, gene_starts, prom_starts, ncrna_starts = {}, {}, {}, {}
    exon_bp = gene_bp = prom_bp = ncrna_bp = 0

    for c in chr_len:
        merged_exons[c] = merge_intervals(exons[c])
        merged_genes[c] = merge_intervals([(s, e) for s, e, _, _ in genes[c]])
        merged_proms[c] = merge_intervals([(s, e) for s, e, _ in promoters[c]])
        merged_ncrnas[c] = merge_intervals(ncrnas[c])
        exon_starts[c] = [x[0] for x in merged_exons[c]]
        gene_starts[c] = [x[0] for x in merged_genes[c]]
        prom_starts[c] = [x[0] for x in merged_proms[c]]
        ncrna_starts[c] = [x[0] for x in merged_ncrnas[c]]
        exon_bp += total_bp(merged_exons[c])
        gene_bp += total_bp(merged_genes[c])
        prom_bp += total_bp(merged_proms[c])
        ncrna_bp += total_bp(merged_ncrnas[c])

    intron_bp = max(0, gene_bp - exon_bp)
    intergenic_bp = max(0, total_genome_bp - gene_bp - prom_bp - ncrna_bp)

    print(
        f"Parsed {len(gene_meta):,} EVM genes across {len(genes)} chromosomes "
        f"(Chromosome_9: {len(genes['Chromosome_9']):,} genes)"
    )

    # 2. Classify each DML into mutually exclusive compartments & map to genes
    comp_counts = Counter()
    chr_comp = defaultdict(Counter)
    dml_gene_rows = []
    dml_comp_list = []

    for idx, row in dml_df.iterrows():
        c = row["chr"]
        s, e = int(row["start"]), int(row["end"])
        md, pv, qv = float(row["meth.diff"]), float(row["pvalue"]), float(row["qvalue"])
        in_exon = overlaps_merged(merged_exons[c], exon_starts[c], s, e)
        in_gene = overlaps_merged(merged_genes[c], gene_starts[c], s, e)
        in_prom = overlaps_merged(merged_proms[c], prom_starts[c], s, e)
        in_ncrna = overlaps_merged(merged_ncrnas[c], ncrna_starts[c], s, e)

        if in_exon:
            comp = "Exon"
        elif in_gene:
            comp = "Intron"
        elif in_prom:
            comp = "Promoter (2kb)"
        elif in_ncrna:
            comp = "ncRNA"
        else:
            comp = "Intergenic"

        comp_counts[comp] += 1
        chr_comp[c][comp] += 1
        dml_comp_list.append(comp)

        if in_gene:
            for gs, ge, gstr, gid in genes[c]:
                if s <= ge and e >= gs:
                    dml_gene_rows.append(
                        {
                            "dml_idx": idx,
                            "chr": c,
                            "dml_start": s,
                            "dml_end": e,
                            "meth_diff": md,
                            "pvalue": pv,
                            "qvalue": qv,
                            "compartment": comp,
                            "gene_id": gid,
                            "gene_start": gs,
                            "gene_end": ge,
                            "gene_strand": gstr,
                            "gene_length": ge - gs + 1,
                        }
                    )

    # Save chromosome-level summary (with DMLs/Mb and compartments)
    chr_rows = []
    for i in range(1, 15):
        c = f"Chromosome_{i}"
        sub = dml_df[dml_df["chr"] == c]
        n_tot = len(sub)
        n_hyp = int((sub["meth.diff"] > 0).sum())
        n_low = int((sub["meth.diff"] < 0).sum())
        len_mb = chr_len[c] / 1e6
        chr_rows.append(
            {
                "chr": c,
                "length_bp": chr_len[c],
                "length_mb": round(len_mb, 2),
                "total_dmls": n_tot,
                "hyper_dmls": n_hyp,
                "hypo_dmls": n_low,
                "dmls_per_mb": round(n_tot / len_mb, 3),
                "Exon": chr_comp[c]["Exon"],
                "Intron": chr_comp[c]["Intron"],
                "Promoter_2kb": chr_comp[c]["Promoter (2kb)"],
                "ncRNA": chr_comp[c]["ncRNA"],
                "Intergenic": chr_comp[c]["Intergenic"],
            }
        )
    chr_summary_df = pd.DataFrame(chr_rows)
    chr_summary_df.to_csv(os.path.join(args.outdir, "chromosome_summary.tsv"), sep="\t", index=False)

    # Save genomic compartment enrichment table
    bp_map = {
        "Exon": exon_bp,
        "Intron": intron_bp,
        "Promoter (2kb)": prom_bp,
        "ncRNA": ncrna_bp,
        "Intergenic": intergenic_bp,
    }
    comp_rows = []
    print("\n=== Mutually Exclusive Genomic Compartment Enrichment (All 1,118 DMLs) ===")
    for comp in ["Exon", "Intron", "Promoter (2kb)", "ncRNA", "Intergenic"]:
        obs = comp_counts[comp]
        obs_pct = 100.0 * obs / len(dml_df)
        exp_pct = 100.0 * bp_map[comp] / total_genome_bp
        fold = obs_pct / exp_pct if exp_pct > 0 else np.nan
        pval = binom_pvalue(obs, len(dml_df), bp_map[comp] / total_genome_bp)
        comp_rows.append(
            {
                "compartment": comp,
                "dml_count": obs,
                "dml_pct": round(obs_pct, 2),
                "genome_mb": round(bp_map[comp] / 1e6, 2),
                "genome_pct": round(exp_pct, 2),
                "fold_enrichment": round(fold, 2),
                "binomial_p": pval,
            }
        )
        print(
            f"  {comp:16s}: {obs:4d} ({obs_pct:5.2f}%) | Genome: {exp_pct:5.2f}% | "
            f"Fold: {fold:.2f}x | p={pval:.2e}"
        )
    comp_df = pd.DataFrame(comp_rows)
    comp_df.to_csv(os.path.join(args.outdir, "feature_compartments.tsv"), sep="\t", index=False)

    # 3. Gene-level summary (all 14 chromosomes)
    dml_genes_df = pd.DataFrame(dml_gene_rows)
    uniq_dml_genes = sorted(dml_genes_df["gene_id"].unique())
    gene_summary = (
        dml_genes_df.groupby("gene_id")
        .agg(
            chr=("chr", "first"),
            gene_start=("gene_start", "first"),
            gene_end=("gene_end", "first"),
            gene_strand=("gene_strand", "first"),
            gene_length=("gene_length", "first"),
            n_dmls=("dml_idx", "nunique"),
            n_exon_dmls=("compartment", lambda x: int((x == "Exon").sum())),
            n_intron_dmls=("compartment", lambda x: int((x == "Intron").sum())),
            n_hyper=("meth_diff", lambda x: int((x > 0).sum())),
            n_hypo=("meth_diff", lambda x: int((x < 0).sum())),
            mean_meth_diff=("meth_diff", "mean"),
            median_meth_diff=("meth_diff", "median"),
        )
        .reset_index()
    )
    gene_summary["direction"] = np.where(
        (gene_summary["n_hyper"] > 0) & (gene_summary["n_hypo"] == 0),
        "Hypermethylated",
        np.where(
            (gene_summary["n_hypo"] > 0) & (gene_summary["n_hyper"] == 0),
            "Hypomethylated",
            "Mixed",
        ),
    )
    gene_summary["chr_num"] = gene_summary["chr"].str.replace("Chromosome_", "", regex=False).astype(int)
    gene_summary = gene_summary.sort_values(["chr_num", "gene_start"]).drop(columns=["chr_num"])

    n_g_hyper = int((gene_summary["direction"] == "Hypermethylated").sum())
    n_g_hypo = int((gene_summary["direction"] == "Hypomethylated").sum())
    n_g_mixed = int((gene_summary["direction"] == "Mixed").sum())
    g_binom_p = binom_pvalue(n_g_hyper, n_g_hyper + n_g_hypo, 0.5)

    dml_gene_lens = [gene_lengths[g] for g in uniq_dml_genes if g in gene_lengths]
    bg_gene_lens = [l for g, l in gene_lengths.items() if g not in set(uniq_dml_genes)]
    mw = mannwhitneyu(dml_gene_lens, bg_gene_lens, alternative="two-sided")

    print(f"\n=== Gene-Level Summary (All 14 Chromosomes) ===")
    print(
        f"Unique genes with DMLs: {len(gene_summary)} "
        f"(Chromosome_9: {int((gene_summary['chr']=='Chromosome_9').sum())} genes)"
    )
    print(f"Total DML-gene associations: {len(dml_genes_df)} across {dml_genes_df['dml_idx'].nunique()} unique DMLs")
    print(
        f"Direction: Hyper-only={n_g_hyper}, Hypo-only={n_g_hypo}, Mixed={n_g_mixed} "
        f"(Hyper vs Hypo binomial p={g_binom_p:.4f})"
    )
    print(
        f"Mean gene meth_diff={gene_summary['mean_meth_diff'].mean():.2f}%, "
        f"median={gene_summary['mean_meth_diff'].median():.2f}%, "
        f"sd={gene_summary['mean_meth_diff'].std():.2f}%"
    )
    print(
        f"Gene length bias: DML genes median={np.median(dml_gene_lens):,.0f} bp vs "
        f"non-DML genes median={np.median(bg_gene_lens):,.0f} bp (Mann-Whitney p={mw.pvalue:.2e})"
    )

    # 4. Functional annotation & background-controlled enrichment
    ann = pd.read_csv(args.annotation, sep="\t", low_memory=False)
    ann.columns = [
        "GeneID", "NR_des", "NT_des", "eggNOG", "Pfam_des",
        "Swissprot_des", "COG", "ko", "KO", "KEGG_des", "GO",
    ]
    dml_set = set(uniq_dml_genes)
    ann_sub = ann[ann["GeneID"].isin(dml_set)][["GeneID", "NR_des", "Pfam_des", "ko", "KO", "GO"]]
    gene_summary = gene_summary.merge(ann_sub, left_on="gene_id", right_on="GeneID", how="left").drop(columns=["GeneID"])
    gene_summary.to_csv(os.path.join(args.outdir, "genes_with_dmls.tsv"), sep="\t", index=False)

    def run_enrichment(col, pattern, name, out_file):
        term_to_genes = defaultdict(set)
        bg_genes = set()
        for gid, val in zip(ann["GeneID"], ann[col].fillna("")):
            terms = set(re.findall(pattern, str(val)))
            if terms:
                bg_genes.add(gid)
                for t in terms:
                    term_to_genes[t].add(gid)
        dml_in_bg = dml_set & bg_genes
        N = len(bg_genes)
        K = len(dml_in_bg)
        rows = []
        for t, gset in term_to_genes.items():
            a = len(gset & dml_in_bg)
            if a < 2:
                continue
            b = K - a
            c = len(gset) - a
            d = N - K - c
            odds, p = fisher_exact([[a, b], [c, d]], alternative="greater")
            rows.append(
                {
                    "term": t,
                    "dml_count": a,
                    "bg_count": len(gset),
                    "dml_pct": round(100.0 * a / K, 2),
                    "bg_pct": round(100.0 * len(gset) / N, 2),
                    "odds_ratio": round(odds, 2),
                    "pvalue": p,
                }
            )
        res = pd.DataFrame(rows)
        if len(res) > 0:
            res["fdr"] = bh_adjust(res["pvalue"].values)
            res = res.sort_values(["fdr", "pvalue"])
        res.to_csv(os.path.join(args.outdir, out_file), sep="\t", index=False)
        n_sig = int((res["fdr"] <= 0.05).sum()) if len(res) else 0
        print(
            f"\n=== {name} Enrichment (BG={N:,} annotated genes, DML in BG={K}, "
            f"tested terms [>=2 DMLs]={len(res)}, FDR<=0.05: {n_sig}) ==="
        )
        if len(res):
            print(res.head(10).to_string(index=False))
        return res

    run_enrichment("GO", r"GO:\d+", "GO Terms", "enrichment_go.tsv")
    run_enrichment("ko", r"ko\d+", "KEGG Pathways (ko)", "enrichment_kegg.tsv")
    run_enrichment("Pfam_des", r"PF\d+", "Pfam Domains", "enrichment_pfam.tsv")


if __name__ == "__main__":
    main()
