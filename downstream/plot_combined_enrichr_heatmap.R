#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(pheatmap)
})

base_dir <- "${PROJECT_ROOT}/Enrichr_Pathways"
pvalue_cutoff <- 0.005

read_enrichr_set <- function(paths) {
  bind_rows(lapply(paths, read.delim, sep = "\t", check.names = FALSE)) |>
    select(Term, `P-value`) |>
    group_by(Term) |>
    summarise(`P-value` = min(`P-value`, na.rm = TRUE), .groups = "drop")
}

activated_paths <- c(
  file.path(base_dir, "Reactome_Pathways_2024_AR_activated_combined_1625genes.txt"),
  file.path(base_dir, "WikiPathways_2024_Human_AR_activated_combined_1625genes.txt"),
  file.path(base_dir, "MSigDB_Hallmark_2020_AR_activated_combined_1625genes.txt")
)

repressed_paths <- c(
  file.path(base_dir, "Reactome_Pathways_2024_AR_repressed_combined_515genes.txt"),
  file.path(base_dir, "WikiPathways_2024_Human_AR_repressed_combined_515genes.txt"),
  file.path(base_dir, "MSigDB_Hallmark_2020_AR_repressed_combined_515genes.txt")
)

act <- read_enrichr_set(activated_paths)
rep <- read_enrichr_set(repressed_paths)

act_sig <- act |>
  filter(`P-value` < pvalue_cutoff) |>
  rename(Activated = `P-value`)

rep_sig <- rep |>
  filter(`P-value` < pvalue_cutoff) |>
  rename(Repressed = `P-value`)

merged_table <- full_join(act_sig, rep_sig, by = "Term") |>
  mutate(
    Activated = ifelse(is.na(Activated), 1, Activated),
    Repressed = ifelse(is.na(Repressed), 1, Repressed)
  )

mat <- merged_table |>
  mutate(
    Activated = -log10(Activated),
    Repressed = -log10(Repressed)
  ) |>
  as.data.frame()

rownames(mat) <- mat$Term
mat <- as.matrix(mat[, c("Activated", "Repressed")])

pdf_out <- file.path(base_dir, "combined_enrichr_activated_vs_repressed_heatmap.pdf")
png_out <- file.path(base_dir, "combined_enrichr_activated_vs_repressed_heatmap.png")
table_out <- file.path(base_dir, "combined_enrichr_activated_vs_repressed_scores.tsv")

plot_heatmap <- function(filename, width, height) {
  pheatmap(
    mat,
    color = colorRampPalette(c("white", "orchid"))(100),
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    border_color = NA,
    fontsize_row = 9,
    fontsize_col = 10,
    filename = filename,
    width = width,
    height = height
  )
}

plot_height <- max(6, nrow(mat) * 0.16)
plot_heatmap(pdf_out, width = 7.5, height = plot_height)
plot_heatmap(png_out, width = 7.5, height = plot_height)

score_table <- merged_table |>
  transmute(
    Term,
    Activated_score = -log10(Activated),
    Repressed_score = -log10(Repressed)
  ) |>
  arrange(desc(pmax(Activated_score, Repressed_score)))

write.table(score_table, table_out, sep = "\t", quote = FALSE, row.names = FALSE)

cat("Activated significant terms:", nrow(act_sig), "\n")
cat("Repressed significant terms:", nrow(rep_sig), "\n")
cat("Merged terms:", nrow(merged_table), "\n")
cat("Wrote:", pdf_out, "\n")
cat("Wrote:", png_out, "\n")
cat("Wrote:", table_out, "\n")
