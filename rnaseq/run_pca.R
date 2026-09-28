#!/usr/bin/env Rscript
# PCA per medium, on the DESeq2 variance-stabilised counts.

suppressPackageStartupMessages(library(DESeq2))

results_dir <- "${PROJECT_ROOT}/9DK3P7_results"
matrix_file <- file.path(results_dir, "9DK3P7-expression-matrix.tsv")
stats_dir   <- file.path(results_dir, "9DK3P7_mapping-stats")
out_dir     <- file.path(results_dir, "deseq2")

n_top <- 500          # most variable genes used for the projection
treatment_levels <- c("DMSO", "Enz", "ARD", "DHT")

sample_files <- list.files(stats_dir, pattern = "\\.tsv$")
parsed <- regmatches(
  sample_files,
  regexec("^(9DK3P7_(\\d+))_\\d+_VC_(FBS|CS)_([A-Za-z0-9]+)_(\\d+)\\.tsv$", sample_files)
)
coldata <- data.frame(
  sample    = sub("\\.tsv$", "", sample_files),
  column    = paste0(vapply(parsed, `[`, "", 2), "_count"),
  medium    = vapply(parsed, `[`, "", 4),
  treatment = factor(vapply(parsed, `[`, "", 5), levels = treatment_levels),
  replicate = vapply(parsed, `[`, "", 6),
  stringsAsFactors = FALSE
)

mat <- read.delim(matrix_file, check.names = FALSE)
counts_all <- as.matrix(mat[, coldata$column])
rownames(counts_all) <- mat$gene_id
colnames(counts_all) <- coldata$sample
counts_all <- round(counts_all)
mode(counts_all) <- "integer"

all_scores <- list()
for (medium in c("FBS", "CS")) {
  cd  <- droplevels(coldata[coldata$medium == medium, ])
  cts <- counts_all[, cd$sample, drop = FALSE]
  cts <- cts[rowSums(cts) >= 10, , drop = FALSE]

  dds <- DESeqDataSetFromMatrix(cts, cd, ~ treatment)
  vsd <- vst(dds, blind = TRUE)

  v <- rowVars(assay(vsd))
  top <- order(v, decreasing = TRUE)[seq_len(min(n_top, length(v)))]
  pca <- prcomp(t(assay(vsd)[top, ]), center = TRUE, scale. = FALSE)
  pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)

  scores <- data.frame(
    medium = medium,
    sample = rownames(pca$x),
    treatment = cd$treatment[match(rownames(pca$x), cd$sample)],
    replicate = cd$replicate[match(rownames(pca$x), cd$sample)],
    PC1 = pca$x[, 1], PC2 = pca$x[, 2],
    PC3 = if (ncol(pca$x) >= 3) pca$x[, 3] else NA,
    pc1_var = pct[1], pc2_var = pct[2],
    pc3_var = if (length(pct) >= 3) pct[3] else NA,
    n_genes = length(top),
    stringsAsFactors = FALSE
  )
  all_scores[[medium]] <- scores

  cat(sprintf("%s: %d samples, %d genes after prefilter, top %d variable used\n",
              medium, ncol(cts), nrow(cts), length(top)))
  cat(sprintf("   PC1 %.1f%%   PC2 %.1f%%   PC3 %.1f%%\n", pct[1], pct[2],
              if (length(pct) >= 3) pct[3] else NA))
}

out <- do.call(rbind, all_scores)
write.csv(out, file.path(out_dir, "pca_scores.csv"), row.names = FALSE)
cat(sprintf("wrote %s\n", file.path(out_dir, "pca_scores.csv")))
