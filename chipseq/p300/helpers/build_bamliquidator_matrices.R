suppressPackageStartupMessages({
  library(hdf5r)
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
input_root <- file.path(project_root, "BAM_liquidator")
output_dir <- file.path(project_root, "BAM_liquidator_matrices")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

read_counts_h5 <- function(path) {
  h5 <- H5File$new(path, mode = "r")
  on.exit(h5$close_all())

  df <- h5[["region_counts"]][]
  as_tibble(df) %>%
    transmute(
      chromosome,
      start,
      stop,
      strand,
      region_name,
      normalized_count
    )
}

sample_label_from_path <- function(path) {
  sample_dir <- basename(dirname(path))
  sample_dir %>%
    str_remove("_sorted_marked_bl_mapped\\.q30$") %>%
    str_remove("_sorted_coord$")
}

build_matrix_for_bed <- function(bed_dir) {
  counts_files <- list.files(
    bed_dir,
    pattern = "^counts\\.h5$",
    recursive = TRUE,
    full.names = TRUE
  )

  if (length(counts_files) == 0) {
    stop("No counts.h5 files found in ", bed_dir)
  }

  sample_tables <- map(counts_files, function(path) {
    sample_label <- sample_label_from_path(path)
    read_counts_h5(path) %>%
      rename(!!sample_label := normalized_count)
  })

  merged <- reduce(
    sample_tables,
    full_join,
    by = c("chromosome", "start", "stop", "strand", "region_name")
  ) %>%
    arrange(factor(chromosome, levels = c(paste0("chr", 1:22), "chrX", "chrY", "chrM")), start, stop)

  bed_name <- basename(bed_dir)
  write_tsv(merged, file.path(output_dir, paste0(bed_name, "_normalized_counts.tsv")))
}

bed_dirs <- list.dirs(input_root, recursive = FALSE, full.names = TRUE)
walk(bed_dirs, build_matrix_for_bed)
