suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(readr)
  library(stringr)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- "--file="
script_path <- sub(file_arg, "", args[grep(file_arg, args)])
project_root <- normalizePath(file.path(dirname(script_path), "..", ".."))
stats_dir <- file.path(project_root, "stats")
plot_dir <- file.path(stats_dir, "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

summary_path <- file.path(stats_dir, "replicate_signal_summary.tsv")
if (!file.exists(summary_path)) {
  stop("Missing replicate summary file: ", summary_path)
}

replicate_summary <- read_tsv(summary_path, show_col_types = FALSE) %>%
  filter(metric == "mean") %>%
  mutate(
    condition = factor(condition, levels = c("DMSO", "Enz", "DHT")),
    matrix_name = factor(
      matrix_name,
      levels = c(
        "AR_activated_6h",
        "AR_repressed_6h",
        "AR_activated_24h",
        "AR_repressed_24h"
      )
    )
  )

condition_colors <- c(
  DMSO = "#4C566A",
  Enz = "#BF616A",
  DHT = "#5E81AC"
)

make_plot <- function(df, matrix_name_value) {
  p <- ggplot(df, aes(x = condition, y = value, color = condition)) +
    geom_point(
      position = position_jitter(width = 0.08, height = 0),
      size = 2.4,
      alpha = 0.9
    ) +
    stat_summary(
      fun = mean,
      geom = "crossbar",
      aes(ymin = after_stat(y), ymax = after_stat(y)),
      width = 0.45,
      linewidth = 0.5,
      color = "black"
    ) +
    scale_color_manual(values = condition_colors) +
    labs(
      title = matrix_name_value,
      x = NULL,
      y = "Mean normalized signal across regions"
    ) +
    theme_classic(base_size = 11) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5),
      axis.text.x = element_text(color = "black"),
      axis.text.y = element_text(color = "black")
    )

  ggsave(
    filename = file.path(plot_dir, paste0(matrix_name_value, "_replicate_means.pdf")),
    plot = p,
    width = 4.2,
    height = 4.5
  )
}

replicate_summary %>%
  split(.$matrix_name) %>%
  purrr::iwalk(~ make_plot(.x, .y))

combined_plot <- ggplot(replicate_summary, aes(x = condition, y = value, color = condition)) +
  geom_point(
    position = position_jitter(width = 0.08, height = 0),
    size = 2.2,
    alpha = 0.9
  ) +
  stat_summary(
    fun = mean,
    geom = "crossbar",
    aes(ymin = after_stat(y), ymax = after_stat(y)),
    width = 0.45,
    linewidth = 0.45,
    color = "black"
  ) +
  scale_color_manual(values = condition_colors) +
  labs(
    x = NULL,
    y = "Mean normalized signal across regions"
  ) +
  facet_wrap(~ matrix_name, scales = "free_y") +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold")
  )

ggsave(
  filename = file.path(plot_dir, "all_bedfiles_replicate_means.pdf"),
  plot = combined_plot,
  width = 8.5,
  height = 6.5
)
