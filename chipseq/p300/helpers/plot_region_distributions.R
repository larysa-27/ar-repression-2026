suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(purrr)
  library(readr)
  library(scales)
  library(stringr)
  library(tidyr)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- "--file="
script_path <- sub(file_arg, "", args[grep(file_arg, args)])
project_root <- normalizePath(file.path(dirname(script_path), "..", ".."))
stats_dir <- file.path(project_root, "stats")
matrix_dir <- file.path(project_root, "BAM_liquidator_matrices")
plot_dir <- file.path(stats_dir, "region_distribution_plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
summary_tests_path <- file.path(stats_dir, "summary_region_tests.tsv")

condition_colors <- c(
  DMSO = "#6B7280",
  Enz = "#E77C8E",
  DHT = "#0F766E"
)

matrix_order <- c(
  "AR_activated_6h",
  "AR_repressed_6h",
  "AR_activated_24h",
  "AR_repressed_24h"
)

summary_tests <- if (file.exists(summary_tests_path)) {
  read_tsv(summary_tests_path, show_col_types = FALSE)
} else {
  tibble()
}

sig_label <- function(p) {
  case_when(
    is.na(p) ~ "ns",
    p < 0.0001 ~ "****",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
    TRUE ~ "ns"
  )
}

add_sig_brackets <- function(plot_obj, df, matrix_name_value, log_scale = FALSE) {
  test_df <- summary_tests %>%
    filter(matrix_name == matrix_name_value)

  if (nrow(test_df) == 0) {
    return(plot_obj)
  }

  y_max <- max(df$signal, na.rm = TRUE)
  y_min_pos <- min(df$signal[df$signal > 0], na.rm = TRUE)
  if (!is.finite(y_min_pos)) y_min_pos <- 1e-4

  if (log_scale) {
    base_y <- y_max * 1.15
    step_y <- y_max * 0.22
    tick <- y_max * 0.04
  } else {
    span <- max(df$signal, na.rm = TRUE) - min(df$signal, na.rm = TRUE)
    if (!is.finite(span) || span == 0) span <- y_max * 0.25
    base_y <- y_max + span * 0.10
    step_y <- span * 0.14
    tick <- span * 0.03
  }

  comparisons <- tribble(
    ~comparison,       ~x1, ~x2, ~offset,
    "DMSO_vs_Enz",       1,   2,       3,
    "DHT_vs_DMSO",       1,   3,       2,
    "DHT_vs_Enz",        2,   3,       1
  ) %>%
    left_join(test_df, by = "comparison") %>%
    mutate(
      label = sig_label(wilcox_p_value),
      y = base_y + offset * step_y
    )

  for (i in seq_len(nrow(comparisons))) {
    row <- comparisons[i, ]
    plot_obj <- plot_obj +
      annotate("segment", x = row$x1, xend = row$x2, y = row$y, yend = row$y, linewidth = 0.45) +
      annotate("segment", x = row$x1, xend = row$x1, y = row$y, yend = row$y - tick, linewidth = 0.45) +
      annotate("segment", x = row$x2, xend = row$x2, y = row$y, yend = row$y - tick, linewidth = 0.45) +
      annotate("text", x = (row$x1 + row$x2) / 2, y = row$y + tick * 0.6, label = row$label, size = 6)
  }

  plot_obj
}

make_condition_mean_plot <- function(matrix_name) {
  path <- file.path(stats_dir, paste0(matrix_name, "_region_stats.tsv"))
  df <- read_tsv(path, show_col_types = FALSE) %>%
    select(region_name, DMSO_mean, Enz_mean, DHT_mean) %>%
    pivot_longer(
      cols = c(DMSO_mean, Enz_mean, DHT_mean),
      names_to = "condition",
      values_to = "signal"
    ) %>%
    mutate(
      condition = condition %>%
        str_remove("_mean$") %>%
        factor(levels = c("DMSO", "Enz", "DHT"))
    )

  base_plot <- ggplot(df, aes(x = condition, y = signal, color = condition, fill = condition)) +
    geom_boxplot(
      outlier.shape = NA,
      width = 0.38,
      alpha = 0.18,
      linewidth = 0.5
    ) +
    geom_jitter(
      width = 0.12,
      height = 0,
      alpha = 0.45,
      size = 0.85
    ) +
    stat_summary(
      fun = mean,
      geom = "crossbar",
      aes(ymin = after_stat(y), ymax = after_stat(y)),
      width = 0.32,
      linewidth = 0.5,
      color = "black"
    ) +
    scale_color_manual(values = condition_colors) +
    scale_fill_manual(values = condition_colors) +
    labs(
      title = paste0(matrix_name, ": region means by condition"),
      x = NULL,
      y = "Normalized signal"
    ) +
    theme_classic(base_size = 13) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      axis.title.y = element_text(size = 15, face = "bold"),
      axis.text.x = element_text(size = 14, face = "bold", color = "black"),
      axis.text.y = element_text(size = 13, face = "bold", color = "black")
    )

  p <- add_sig_brackets(base_plot, df, matrix_name, log_scale = FALSE)

  ggsave(
    file.path(plot_dir, paste0(matrix_name, "_condition_mean_distribution.pdf")),
    p,
    width = 4.8,
    height = 5.2
  )

  p_log <- base_plot +
    scale_y_log10(labels = label_number()) +
    coord_cartesian(ylim = c(max(min(df$signal[df$signal > 0], na.rm = TRUE), 1e-4), NA)) +
    labs(y = "Normalized signal (log10)")

  p_log <- add_sig_brackets(p_log, df %>% filter(signal > 0), matrix_name, log_scale = TRUE)

  ggsave(
    file.path(plot_dir, paste0(matrix_name, "_condition_mean_distribution_log.pdf")),
    p_log,
    width = 4.8,
    height = 5.2
  )
}

make_replicate_plot <- function(matrix_name) {
  path <- file.path(matrix_dir, paste0(matrix_name, "_normalized_counts.tsv"))
  df <- read_tsv(path, show_col_types = FALSE) %>%
    pivot_longer(
      cols = starts_with("VC_p300_"),
      names_to = "sample",
      values_to = "signal"
    ) %>%
    mutate(
      condition = case_when(
        str_detect(sample, "DMSO") ~ "DMSO",
        str_detect(sample, "Enz") ~ "Enz",
        str_detect(sample, "DHT") ~ "DHT",
        TRUE ~ "Other"
      ),
      sample_short = case_when(
        sample == "VC_p300_DMSO_1" ~ "D1",
        sample == "VC_p300_DMSO_2" ~ "D2",
        sample == "VC_p300_DMSO_3" ~ "D3",
        sample == "VC_p300_Enz_1" ~ "E1",
        sample == "VC_p300_Enz_2" ~ "E2",
        sample == "VC_p300_Enz_3" ~ "E3",
        sample == "VC_p300_DHT_1" ~ "T1",
        sample == "VC_p300_DHT_2" ~ "T2",
        sample == "VC_p300_DHT_3" ~ "T3",
        TRUE ~ sample
      ),
      condition = factor(condition, levels = c("DMSO", "Enz", "DHT")),
      sample = factor(
        sample,
        levels = c(
          "VC_p300_DMSO_1", "VC_p300_DMSO_2", "VC_p300_DMSO_3",
          "VC_p300_Enz_1", "VC_p300_Enz_2", "VC_p300_Enz_3",
          "VC_p300_DHT_1", "VC_p300_DHT_2", "VC_p300_DHT_3"
        )
      )
    )

  p <- ggplot(df, aes(x = sample, y = signal, color = condition, fill = condition)) +
    geom_boxplot(
      outlier.shape = NA,
      width = 0.34,
      alpha = 0.18,
      linewidth = 0.45
    ) +
    geom_jitter(
      width = 0.10,
      height = 0,
      alpha = 0.35,
      size = 0.65
    ) +
    stat_summary(
      fun = mean,
      geom = "crossbar",
      aes(ymin = after_stat(y), ymax = after_stat(y)),
      width = 0.26,
      linewidth = 0.45,
      color = "black"
    ) +
    scale_color_manual(values = condition_colors) +
    scale_fill_manual(values = condition_colors) +
    labs(
      title = paste0(matrix_name, ": region signal by replicate"),
      x = NULL,
      y = "Normalized signal"
    ) +
    theme_classic(base_size = 12) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, size = 13, face = "bold"),
      axis.title.y = element_text(size = 14, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 12, face = "bold", color = "black"),
      axis.text.y = element_text(size = 12, face = "bold", color = "black")
    ) +
    scale_x_discrete(labels = setNames(df$sample_short[match(levels(df$sample), df$sample)], levels(df$sample)))

  ggsave(
    file.path(plot_dir, paste0(matrix_name, "_replicate_distribution.pdf")),
    p,
    width = 8.8,
    height = 5.2
  )

  p_log <- p +
    scale_y_log10(labels = label_number()) +
    coord_cartesian(ylim = c(max(min(df$signal[df$signal > 0], na.rm = TRUE), 1e-4), NA)) +
    labs(y = "Normalized signal (log10)")

  ggsave(
    file.path(plot_dir, paste0(matrix_name, "_replicate_distribution_log.pdf")),
    p_log,
    width = 8.8,
    height = 5.2
  )
}

walk(matrix_order, make_condition_mean_plot)
walk(matrix_order, make_replicate_plot)
