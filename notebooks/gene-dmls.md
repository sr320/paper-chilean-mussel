# Genes with DMLs — Verified Summary Report (All 14 Chromosomes)

Generated reproducibly by `scripts/reanalyze_dmls.py` from `data/DML.txt` and `INCAR_Mch_V1.gff3` (with `Chrormosome_9` normalized to `Chromosome_9` and full-span `NR` CDS records excluded).

## Summary Statistics
- **Total unique genes with DMLs**: 182 (including 23 on `Chromosome_9`)
- **Total DML–gene associations**: 257 (across 14/14 chromosomes)
- **Direction breakdown**: 84 hypermethylated-only, 92 hypomethylated-only, 6 mixed
- **Gene-level mean methylation difference**: -2.10% (median: -25.87%, SD: 40.56%)

## Distribution by Chromosome

| Chromosome | Unique Genes | % of 182 Genes | Total DMLs in Genes | Hyper-only | Hypo-only | Mixed |
|------------|-------------:|---------------:|--------------------:|-----------:|----------:|------:|
| Chromosome_1 | 23 | 12.6% | 25 | 15 | 7 | 1 |
| Chromosome_2 | 14 | 7.7% | 16 | 4 | 10 | 0 |
| Chromosome_3 | 14 | 7.7% | 34 | 3 | 11 | 0 |
| Chromosome_4 | 14 | 7.7% | 16 | 10 | 4 | 0 |
| Chromosome_5 | 12 | 6.6% | 13 | 7 | 5 | 0 |
| Chromosome_6 | 18 | 9.9% | 30 | 6 | 12 | 0 |
| Chromosome_7 | 3 | 1.6% | 4 | 2 | 1 | 0 |
| Chromosome_8 | 18 | 9.9% | 24 | 7 | 11 | 0 |
| Chromosome_9 | 23 | 12.6% | 33 | 8 | 13 | 2 |
| Chromosome_10 | 5 | 2.7% | 5 | 4 | 1 | 0 |
| Chromosome_11 | 20 | 11.0% | 25 | 8 | 10 | 2 |
| Chromosome_12 | 7 | 3.8% | 12 | 4 | 3 | 0 |
| Chromosome_13 | 2 | 1.1% | 6 | 1 | 1 | 0 |
| Chromosome_14 | 9 | 4.9% | 14 | 5 | 3 | 1 |

## Complete Table

The full per-gene table with genomic coordinates, exon/intron DML counts, directionality, and NR/Pfam/KEGG/GO annotations is stored in [`data/genes_with_dmls.tsv`](../data/genes_with_dmls.tsv).

### Top Multi-DML Genes (≥3 DMLs)

| Gene ID | Chromosome | Coordinates | DMLs | Direction | Mean Diff (%) | NR Description |
|---------|------------|-------------|-----:|-----------|--------------:|----------------|
| `MCH016923.1` | Chromosome_3 | 55,932,548–55,950,713 | 16 | Hypomethylated | -33.1% | XP_022345338.1(proline-serine-threonine phosphatase-interacting pro... |
| `MCH008986.1` | Chromosome_12 | 76,503,543–76,510,345 | 6 | Hypermethylated | +36.4% | XP_021354438.1(forkhead box protein A1-A-like [Mizuhopecten yessoen... |
| `MCH010621.1` | Chromosome_13 | 56,867,343–56,872,755 | 5 | Hypomethylated | -45.2% | - |
| `MCH024329.1` | Chromosome_6 | 1,676,519–1,700,996 | 5 | Hypermethylated | +50.0% | XP_021380239.1(embryonic stem cell-specific 5-hydroxymethylcytosine... |
| `MCH012029.1` | Chromosome_14 | 22,076,544–22,122,387 | 4 | Mixed | +26.8% | XP_011444428.1(PREDICTED: 5'-3' exoribonuclease 1 [Crassostrea giga... |
| `MCH017280.1` | Chromosome_3 | 74,563,815–74,570,247 | 4 | Hypermethylated | +32.2% | AKS48186.1(collagen-like protein-8, partial [Mytilus galloprovincia... |
| `MCH024899.1` | Chromosome_6 | 29,809,762–29,817,549 | 4 | Hypomethylated | -36.2% | XP_021340650.1(fibrinogen C domain-containing protein 1-B-like [Miz... |
| `MCH031545.1` | Chromosome_8 | 101,687,228–101,688,094 | 4 | Hypermethylated | +32.0% | - |
| `MCH031724.1` | Chromosome_8 | 113,241,186–113,254,258 | 4 | Hypomethylated | -37.9% | XP_021360837.1(tubulin-specific chaperone cofactor E-like protein [... |
| `MCH032596.1` | Chromosome_9 | 23,705,454–23,730,097 | 4 | Hypermethylated | +28.9% | XP_022317646.1(myosin heavy chain, striated muscle-like isoform X3 ... |
| `MCH019850.1` | Chromosome_4 | 63,014,503–63,017,997 | 3 | Hypermethylated | +32.1% | XP_002596700.1(hypothetical protein BRAFLDRAFT_78402 [Branchiostoma... |
| `MCH025660.1` | Chromosome_6 | 77,584,768–77,611,404 | 3 | Hypomethylated | -41.8% | AJQ21516.1(MACPF domain-containing protein 1 [Mytilus galloprovinci... |
| `MCH032919.1` | Chromosome_9 | 37,365,087–37,418,545 | 3 | Mixed | +12.1% | XP_022315354.1(LOW QUALITY PROTEIN: Golgi-specific brefeldin A-resi... |
| `MCH033878.1` | Chromosome_9 | 92,982,657–93,018,395 | 3 | Hypomethylated | -51.7% | XP_011429518.1(PREDICTED: putative ZDHHC-type palmitoyltransferase ... |
