# DNA Methylation in *Mytilus chilensis*

Quarto manuscript repository investigating genome-wide DNA methylation differences between *Mytilus chilensis* populations from two contrasting Chilean seedbeds—Cochamó (41°S) and Yaldad (43°S)—using whole-genome bisulfite sequencing (WGBS).

## Repository Structure

- `index.qmd` — Main Quarto manuscript source (renders to HTML, DOCX, JATS, and AGU PDF).
- `data/DML.txt` — Differentially methylated loci (1,118 CpG loci; `|meth.diff| >= 25%`, `q <= 0.05`) from `methylKit`.
- `data/wgbs_qc_summary.tsv` — Per-sample WGBS alignment, deduplication, effective coverage, and methylation QC table (from Bismark/MultiQC).
- `data/chromosome_summary.tsv` — Per-chromosome DML counts, lengths, DMLs/Mb, and mutually exclusive compartment counts across all 14 chromosomes.
- `data/feature_compartments.tsv` — Genomic compartment enrichment (Exon, Intron, Promoter 2 kb, ncRNA, Intergenic).
- `data/genes_with_dmls.tsv` — Verified table of all 182 unique DML-bearing genes across all 14 chromosomes (with `Chromosome_9` included) and functional annotations.
- `data/enrichment_go.tsv`, `data/enrichment_kegg.tsv`, `data/enrichment_pfam.tsv` — Background-controlled Fisher’s exact enrichment results (BH-FDR).
- `data/pca_scores.tsv`, `data/sample_correlation_matrix.tsv`, `data/tested_cpg_summary.tsv` — Global CpG methylation PCA scores, sample Pearson correlation matrix, and coverage filtering summary (529,663 unified CpGs).
- `scripts/reanalyze_dmls.py` — Full reproducible annotation, compartment enrichment, and GO/KEGG/Pfam enrichment pipeline.
- `scripts/compute_pca_qc.py` — Reproducible CpG filtering, correlation, and PCA QC script from Bismark `.cov.gz` files.
- `scripts/summarize_dmls.R` — Standalone R validation script for `data/DML.txt`.
- `images/` — Figures embedded in the manuscript.
- `notebooks/` — Supplementary exploratory notebooks and notes.
- `references.bib` — Bibliography in BibTeX format.

## Rendering the Manuscript

```bash
quarto render
```

## Validating DML Data

```bash
Rscript scripts/summarize_dmls.R data/DML.txt
# With a reference GFF3 to recompute deduplicated gene/feature overlaps (fixing Chromosome_9):
Rscript scripts/summarize_dmls.R data/DML.txt path/to/Mchilensis.gff3 results/
```
