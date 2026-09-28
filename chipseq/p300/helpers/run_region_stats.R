suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
  library(readr)
  library(stringr)
  library(tidyr)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- "--file="
script_path <- sub(file_arg, "", args[grep(file_arg, args)])
project_root <- normalizePath(file.path(dirname(script_path), "..", ".."))
input_dir <- file.path(project_root, "BAM_liquidator_matrices")
output_dir <- file.path(project_root, "stats")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

matrix_files <- list.files(
  input_dir,
  pattern = "_normalized_counts\\.tsv$",
  full.names = TRUE
)

if (length(matrix_files) == 0) {
  stop("No normalized count matrices found in ", input_dir)
}

metadata_cols <- c("chromosome", "start", "stop", "strand", "region_name")

extract_condition_columns <- function(df, prefix) {
  grep(paste0("^", prefix, "_"), colnames(df), value = TRUE)
}

compute_replicate_summary <- function(df, cols, condition_name, metric_name, matrix_name) {
  tibble(
    matrix_name = matrix_name,
    condition = condition_name,
    replicate = cols,
    metric = metric_name,
    value = map_dbl(cols, ~ metric_name_fn[[metric_name]](df[[.x]], na.rm = TRUE))
  )
}

metric_name_fn <- list(
  mean = mean,
  median = median
)

run_matrix_stats <- function(path) {
  matrix_name <- path %>%
    basename() %>%
    str_remove("_normalized_counts\\.tsv$")

  df <- read_tsv(path, show_col_types = FALSE)

  dht_cols <- extract_condition_columns(df, "VC_p300_DHT")
  dmso_cols <- extract_condition_columns(df, "VC_p300_DMSO")
  enz_cols <- extract_condition_columns(df, "VC_p300_Enz")

  region_stats <- df %>%
    mutate(
      DHT_mean = rowMeans(across(all_of(dht_cols)), na.rm = TRUE),
      DMSO_mean = rowMeans(across(all_of(dmso_cols)), na.rm = TRUE),
      Enz_mean = rowMeans(across(all_of(enz_cols)), na.rm = TRUE),
      DMSO_minus_Enz = DMSO_mean - Enz_mean,
      DHT_minus_Enz = DHT_mean - Enz_mean,
      DHT_minus_DMSO = DHT_mean - DMSO_mean
    )

  write_tsv(
    region_stats,
    file.path(output_dir, paste0(matrix_name, "_region_stats.tsv"))
  )

  region_test_summary <- tibble(
    matrix_name = matrix_name,
    comparison = c("DMSO_vs_Enz", "DHT_vs_Enz", "DHT_vs_DMSO"),
    wilcox_p_value = c(
      wilcox.test(region_stats$DMSO_mean, region_stats$Enz_mean, paired = TRUE)$p.value,
      wilcox.test(region_stats$DHT_mean, region_stats$Enz_mean, paired = TRUE)$p.value,
      wilcox.test(region_stats$DHT_mean, region_stats$DMSO_mean, paired = TRUE)$p.value
    ),
    mean_difference = c(
      mean(region_stats$DMSO_minus_Enz, na.rm = TRUE),
      mean(region_stats$DHT_minus_Enz, na.rm = TRUE),
      mean(region_stats$DHT_minus_DMSO, na.rm = TRUE)
    ),
    median_difference = c(
      median(region_stats$DMSO_minus_Enz, na.rm = TRUE),
      median(region_stats$DHT_minus_Enz, na.rm = TRUE),
      median(region_stats$DHT_minus_DMSO, na.rm = TRUE)
    )
  )

  replicate_summary <- bind_rows(
    compute_replicate_summary(df, dht_cols, "DHT", "mean", matrix_name),
    compute_replicate_summary(df, dht_cols, "DHT", "median", matrix_name),
    compute_replicate_summary(df, dmso_cols, "DMSO", "mean", matrix_name),
    compute_replicate_summary(df, dmso_cols, "DMSO", "median", matrix_name),
    compute_replicate_summary(df, enz_cols, "Enz", "mean", matrix_name),
    compute_replicate_summary(df, enz_cols, "Enz", "median", matrix_name)
  )

  list(
    region_tests = region_test_summary,
    replicate_summary = replicate_summary
  )
}

results <- map(matrix_files, run_matrix_stats)

bind_rows(map(results, "region_tests")) %>%
  write_tsv(file.path(output_dir, "summary_region_tests.tsv"))

bind_rows(map(results, "replicate_summary")) %>%
  write_tsv(file.path(output_dir, "replicate_signal_summary.tsv"))
