#!/usr/bin/env Rscript
# Direct ARD vs Enz contrast, per medium. Asks whether the two AR-blocking
# agents differ from each other, rather than each differing from DMSO.

suppressPackageStartupMessages(library(DESeq2))

results_dir <- "${PROJECT_ROOT}/9DK3P7_results"
matrix_file <- file.path(results_dir, "9DK3P7-expression-matrix.tsv")
stats_dir   <- file.path(results_dir, "9DK3P7_mapping-stats")
out_dir     <- file.path(results_dir, "deseq2")

treatment_levels <- c("DMSO", "Enz", "ARD", "DHT")
alpha <- 0.05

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
  stringsAsFactors = FALSE
)

mat <- read.delim(matrix_file, check.names = FALSE)
gene_meta <- mat[, c("gene_id", "gene_name", "gene_biotype")]
counts_all <- as.matrix(mat[, coldata$column])
rownames(counts_all) <- mat$gene_id
colnames(counts_all) <- coldata$sample
counts_all <- round(counts_all)
mode(counts_all) <- "integer"

for (medium in c("FBS", "CS")) {
  cd  <- droplevels(coldata[coldata$medium == medium, ])
  cd$treatment <- relevel(cd$treatment, ref = "DMSO")
  cts <- counts_all[, cd$sample, drop = FALSE]
  cts <- cts[rowSums(cts) >= 10, , drop = FALSE]

  dds <- DESeqDataSetFromMatrix(cts, cd, ~ treatment)
  dds <- DESeq(dds, quiet = TRUE)

  res <- results(dds, contrast = c("treatment", "ARD", "Enz"), alpha = alpha)
  df  <- as.data.frame(res)
  df$gene_id <- rownames(df)
  meta <- gene_meta[match(df$gene_id, gene_meta$gene_id), ]

  out <- data.frame(
    gene_id = df$gene_id, gene_name = meta$gene_name,
    gene_biotype = meta$gene_biotype, baseMean = df$baseMean,
    log2FoldChange = df$log2FoldChange, lfcSE = df$lfcSE,
    stat = df$stat, pvalue = df$pvalue, padj = df$padj,
    stringsAsFactors = FALSE
  )
  out <- out[order(out$padj, -abs(out$log2FoldChange), na.last = TRUE), ]
  write.csv(out, file.path(out_dir, sprintf("%s_ARD_vs_Enz.deseq2.csv", medium)),
            row.names = FALSE)

  sig <- !is.na(out$padj) & out$padj < alpha
  cat(sprintf("%s ARD vs Enz: %d tested, %d padj<0.05, %d up in ARD, %d up in Enz (FC>1.5)\n",
              medium, nrow(out), sum(sig),
              sum(sig & out$log2FoldChange > 0.584),
              sum(sig & out$log2FoldChange < -0.584)))
}
