# DNA Methylation in *Mytilus chilensis*

Quarto manuscript repository investigating genome-wide DNA methylation differences between *Mytilus chilensis* populations from two contrasting Chilean seedbeds—Cochamó (41°S) and Yaldad (43°S)—using whole-genome bisulfite sequencing (WGBS).

## Repository Structure

- `index.qmd` — Main Quarto manuscript source (renders to HTML, DOCX, JATS, and AGU PDF).
- `data/DML.txt` — Differentially methylated loci (1,118 CpG loci; `|meth.diff| >= 25%`, `q <= 0.05`) from `methylKit`.
- `scripts/summarize_dmls.R` — Reproducible validation, chromosome-level summary, and optional GFF3 feature-overlap script (including `Chromosome_9` seqid normalization and deduplicated feature counting).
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
