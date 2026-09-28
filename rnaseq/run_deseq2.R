#!/usr/bin/env Rscript
# DESeq2 on the 9DK3P7 VCaP RNA-seq count matrix.
# FBS and CS are modelled separately; within each, Enz / ARD / DHT are
# contrasted against DMSO.

suppressPackageStartupMessages({
  library(DESeq2)
})

results_dir <- "${PROJECT_ROOT}/9DK3P7_results"
matrix_file <- file.path(results_dir, "9DK3P7-expression-matrix.tsv")
stats_dir   <- file.path(results_dir, "9DK3P7_mapping-stats")
out_dir     <- file.path(results_dir, "deseq2")
dir.create(out_dir, showWarnings = FALSE)

treatment_levels <- c("DMSO", "Enz", "ARD", "DHT")
contrasts        <- c("Enz", "ARD", "DHT")   # each vs DMSO
alpha            <- 0.05

# ---- sample sheet, parsed from the mapping-stats filenames -----------------
sample_files <- list.files(stats_dir, pattern = "\\.tsv$")
parsed <- regmatches(
  sample_files,
  regexec("^(9DK3P7_(\\d+))_\\d+_VC_(FBS|CS)_([A-Za-z0-9]+)_(\\d+)\\.tsv$", sample_files)
)
stopifnot(all(lengths(parsed) == 6))

coldata <- data.frame(
  sample    = sub("\\.tsv$", "", sample_files),
  column    = paste0(vapply(parsed, `[`, "", 2), "_count"),
  medium    = vapply(parsed, `[`, "", 4),
  treatment = vapply(parsed, `[`, "", 5),
  replicate = vapply(parsed, `[`, "", 6),
  stringsAsFactors = FALSE
)
stopifnot(all(coldata$treatment %in% treatment_levels))
coldata$treatment <- factor(coldata$treatment, levels = treatment_levels)

# ---- count matrix ----------------------------------------------------------
mat <- read.delim(matrix_file, check.names = FALSE)
gene_meta <- mat[, c("gene_id", "gene_name", "gene_biotype")]
stopifnot(all(coldata$column %in% colnames(mat)))

counts_all <- as.matrix(mat[, coldata$column])
rownames(counts_all) <- mat$gene_id
colnames(counts_all) <- coldata$sample
# the pipeline reports fractional (multimapper-apportioned) counts; DESeq2
# needs integers
counts_all <- round(counts_all)
mode(counts_all) <- "integer"

cat(sprintf("matrix: %d genes x %d samples\n", nrow(counts_all), ncol(counts_all)))

annotate <- function(res, dds_rows) {
  df <- as.data.frame(res)
  df$gene_id <- rownames(df)
  meta <- gene_meta[match(df$gene_id, gene_meta$gene_id), ]
  out <- data.frame(
    gene_id      = df$gene_id,
    gene_name    = meta$gene_name,
    gene_biotype = meta$gene_biotype,
    baseMean     = df$baseMean,
    log2FoldChange = df$log2FoldChange,
    lfcSE        = df$lfcSE,
    stat         = df$stat,
    pvalue       = df$pvalue,
    padj         = df$padj,
    stringsAsFactors = FALSE
  )
  out[order(out$padj, -abs(out$log2FoldChange), na.last = TRUE), ]
}

summary_rows <- list()

for (medium in c("FBS", "CS")) {
  keep_samples <- coldata$medium == medium
  cd  <- droplevels(coldata[keep_samples, ])
  cd$treatment <- relevel(factor(cd$treatment, levels = treatment_levels), ref = "DMSO")
  cts <- counts_all[, cd$sample, drop = FALSE]

  # standard prefilter: drop genes with almost no signal anywhere
  cts <- cts[rowSums(cts) >= 10, , drop = FALSE]

  cat(sprintf(
    "\n=== %s: %d samples, %d genes after prefilter (>=10 total reads) ===\n",
    medium, ncol(cts), nrow(cts)
  ))
  print(table(cd$treatment))

  dds <- DESeqDataSetFromMatrix(countData = cts, colData = cd, design = ~ treatment)
  dds <- DESeq(dds)

  norm <- counts(dds, normalized = TRUE)
  norm_out <- data.frame(
    gene_id   = rownames(norm),
    gene_name = gene_meta$gene_name[match(rownames(norm), gene_meta$gene_id)],
    norm,
    check.names = FALSE
  )
  write.csv(
    norm_out,
    file.path(out_dir, sprintf("%s_normalized_counts.csv", medium)),
    row.names = FALSE
  )

  for (trt in contrasts) {
    res <- results(dds, contrast = c("treatment", trt, "DMSO"), alpha = alpha)
    # 'normal' shrinkage: apeglm/ashr are not installed in this R library
    res_shrunk <- lfcShrink(dds, contrast = c("treatment", trt, "DMSO"),
                            res = res, type = "normal", quiet = TRUE)

    out <- annotate(res)
    out$log2FoldChange_shrunk <- res_shrunk$log2FoldChange[match(out$gene_id, rownames(res_shrunk))]

    fname <- sprintf("%s_%s_vs_DMSO.deseq2.csv", medium, trt)
    write.csv(out, file.path(out_dir, fname), row.names = FALSE)

    sig  <- !is.na(out$padj) & out$padj < alpha
    up   <- sig & out$log2FoldChange >  0.584   # > 1.5-fold up
    down <- sig & out$log2FoldChange < -0.584   # > 1.5-fold down
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      medium = medium, contrast = sprintf("%s_vs_DMSO", trt),
      n_tested = nrow(out), n_padj_lt_0.05 = sum(sig),
      n_up_FC1.5 = sum(up), n_down_FC1.5 = sum(down),
      file = fname, stringsAsFactors = FALSE
    )
    cat(sprintf("  %-4s %s vs DMSO: %d padj<%.2f  (%d up / %d down at FC>1.5)\n",
                medium, trt, sum(sig), alpha, sum(up), sum(down)))
  }
}

summary_df <- do.call(rbind, summary_rows)
write.csv(summary_df, file.path(out_dir, "deseq2_summary.csv"), row.names = FALSE)

cat("\n")
print(summary_df[, c("medium", "contrast", "n_tested", "n_padj_lt_0.05",
                     "n_up_FC1.5", "n_down_FC1.5")], row.names = FALSE)
cat(sprintf("\nwrote outputs to %s\n", out_dir))
