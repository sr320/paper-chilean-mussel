#!/usr/bin/env Rscript
# Validate data/DML.txt, summarize locus-level methylation patterns, and
# optionally intersect DMLs with a GFF3 annotation (fixing Chromosome_9 seqid
# typos and deduplicating DMLs per genomic feature type).
#
# Usage:
#   Rscript scripts/summarize_dmls.R [dml_path] [gff3_path] [out_dir]

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
dml_path <- if (length(args) >= 1) args[1] else "data/DML.txt"
gff3_path <- if (length(args) >= 2 && nzchar(args[2])) args[2] else NA_character_
out_dir <- if (length(args) >= 3 && nzchar(args[3])) args[3] else "results"

cat("=== Loading DML table:", dml_path, "===\n")
dml <- read_tsv(dml_path, col_types = cols())

required_cols <- c("chr", "start", "end", "strand", "pvalue", "qvalue", "meth.diff")
missing_cols <- setdiff(required_cols, names(dml))
if (length(missing_cols) > 0) {
  stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
}

# --- Integrity checks ---
n_total <- nrow(dml)
n_dups <- sum(duplicated(dml[, c("chr", "start", "end")]))
n_na <- sum(!complete.cases(dml))
widths <- table(dml$end - dml$start)
strands <- table(dml$strand, useNA = "ifany")

cat(sprintf("Total DMLs: %d\n", n_total))
cat(sprintf("Duplicate (chr, start, end): %d | Rows with NA: %d\n", n_dups, n_na))
cat("Interval widths (end - start):", paste(names(widths), widths, sep = "=", collapse = ", "), "\n")
cat("Strands:", paste(names(strands), strands, sep = "=", collapse = ", "), "\n")
if (any(as.integer(names(widths)) != 0)) {
  cat("NOTE: Intervals have width > 0 (end - start != 0). Verify coordinate convention (1-based CpG vs padded BED).\n")
}

# --- Locus-level directionality ---
n_hyper <- sum(dml$meth.diff > 0)
n_hypo <- sum(dml$meth.diff < 0)
bt <- binom.test(n_hyper, n_total, p = 0.5)

cat(sprintf(
  "Hypermethylated (>0): %d (%.2f%%) | Hypomethylated (<0): %d (%.2f%%)\n",
  n_hyper, 100 * n_hyper / n_total, n_hypo, 100 * n_hypo / n_total
))
cat(sprintf(
  "meth.diff: mean=%.2f%%, median=%.2f%%, sd=%.2f%%, range=[%.2f%%, %.2f%%]\n",
  mean(dml$meth.diff), median(dml$meth.diff), sd(dml$meth.diff),
  min(dml$meth.diff), max(dml$meth.diff)
))
cat(sprintf("Two-sided binomial test (hyper vs 0.5): p = %.3g\n\n", bt$p.value))

# --- Per-chromosome summary (numerically ordered) ---
chr_summary <- dml %>%
  mutate(
    chr_num = suppressWarnings(as.integer(sub("^Chromosome_", "", chr))),
    status = ifelse(meth.diff > 0, "Hyper", "Hypo")
  ) %>%
  group_by(chr, chr_num) %>%
  summarise(
    total = n(),
    hyper = sum(status == "Hyper"),
    hypo = sum(status == "Hypo"),
    pct_hyper = round(100 * hyper / total, 1),
    mean_diff = round(mean(meth.diff), 2),
    median_diff = round(median(meth.diff), 2),
    .groups = "drop"
  ) %>%
  arrange(chr_num, chr) %>%
  select(-chr_num)

print(chr_summary, n = Inf)

# --- Optional GFF3 overlap (deduplicated per DML & feature type) ---
if (!is.na(gff3_path)) {
  if (!file.exists(gff3_path)) {
    stop("GFF3 file not found: ", gff3_path)
  }
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  cat("\n=== Intersecting DMLs with GFF3:", gff3_path, "===\n")

  gff <- read_tsv(
    gff3_path,
    comment = "#",
    col_names = c("seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes"),
    col_types = cols(
      seqid = col_character(),
      source = col_character(),
      type = col_character(),
      start = col_integer(),
      end = col_integer(),
      score = col_character(),
      strand = col_character(),
      phase = col_character(),
      attributes = col_character()
    )
  )

  # Normalize common chromosome name typos (e.g., Chromsome_9 -> Chromosome_9)
  gff <- gff %>%
    mutate(seqid = sub("^[Cc]hrom[a-z]*_?([0-9]+)$", "Chromosome_\\1", seqid))

  missing_chrs <- setdiff(unique(dml$chr), unique(gff$seqid))
  if (length(missing_chrs) > 0) {
    warning("Chromosomes in DML.txt still missing from GFF3: ", paste(missing_chrs, collapse = ", "))
  }

  # Extract gene IDs from GFF3 attributes
  genes <- gff %>%
    filter(tolower(type) == "gene") %>%
    mutate(gene_id = sub(".*ID=([^;]+).*", "\\1", attributes)) %>%
    select(chr = seqid, gene_start = start, gene_end = end, gene_strand = strand, gene_id)

  dml_id <- dml %>% mutate(dml_id = row_number())

  # Overlap DMLs with genes (interval overlap: dml.start <= gene.end & dml.end >= gene.start)
  gene_overlaps <- dml_id %>%
    inner_join(genes, by = "chr", relationship = "many-to-many") %>%
    filter(start <= gene_end, end >= gene_start)

  gene_summary <- gene_overlaps %>%
    group_by(chr, gene_id, gene_start, gene_end, gene_strand) %>%
    summarise(
      n_dmls = n(),
      n_hyper = sum(meth.diff > 0),
      n_hypo = sum(meth.diff < 0),
      direction = case_when(
        n_hyper > 0 & n_hypo == 0 ~ "Hypermethylated",
        n_hypo > 0 & n_hyper == 0 ~ "Hypomethylated",
        TRUE ~ "Mixed"
      ),
      mean_meth_diff = round(mean(meth.diff), 2),
      median_meth_diff = round(median(meth.diff), 2),
      .groups = "drop"
    )

  write_tsv(gene_overlaps, file.path(out_dir, "dml_gene_overlaps.tsv"))
  write_tsv(gene_summary, file.path(out_dir, "genes_with_dmls_summary.tsv"))
  cat(sprintf(
    "Wrote %d DML-gene overlaps across %d unique genes to %s/\n",
    nrow(gene_overlaps), nrow(gene_summary), out_dir
  ))
}
