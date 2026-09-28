#!/usr/bin/env Rscript

base_dir <- "${PROJECT_ROOT}"
hichip_dir <- file.path(base_dir, "HI-ChIP", "GSE172498_RAW")
out_dir <- file.path(base_dir, "HI-ChIP", "plots")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

chrom <- "chr4"
region_start <- 69351920
region_end <- 70544679

loop_files <- list(
  list(
    path = file.path(hichip_dir, "GSM5257995_VCaP_H3K27ac_HiChIP_Veh_significant_loops.txt.gz"),
    label = "Veh",
    color = "#5C3A52"
  ),
  list(
    path = file.path(hichip_dir, "GSM5257996_VCaP_H3K27ac_HiChIP_DHT_2hr_significant_loops.txt.gz"),
    label = "DHT 2h",
    color = "#1D6A70"
  ),
  list(
    path = file.path(hichip_dir, "GSM5257997_VCaP_H3K27ac_HiChIP_DHT_24hr_significant_loops.txt.gz"),
    label = "DHT 24h",
    color = "#C9A227"
  )
)

read_loops <- function(path) {
  x <- read.delim(gzfile(path), check.names = FALSE)
  colnames(x) <- c("chrom1", "start1", "end1", "chrom2", "start2", "end2", "loop_fdr")
  x$chrom1 <- paste0("chr", x$chrom1)
  x$chrom2 <- paste0("chr", x$chrom2)
  x <- subset(
    x,
    chrom1 == chrom &
      chrom2 == chrom &
      start1 < region_end & end1 > region_start &
      start2 < region_end & end2 > region_start
  )
  x$mid1 <- (x$start1 + x$end1) / 2
  x$mid2 <- (x$start2 + x$end2) / 2
  x$span <- x$mid2 - x$mid1
  x <- subset(x, span > 0)
  x$score <- -log10(x$loop_fdr)
  x[order(x$span, decreasing = TRUE), ]
}

draw_arc_panel <- function(df, label, color, show_axis = FALSE) {
  plot(
    NA,
    xlim = c(region_start, region_end),
    ylim = c(0, 1),
    xaxs = "i",
    yaxs = "i",
    xaxt = "n",
    yaxt = "n",
    xlab = "",
    ylab = "",
    bty = "n"
  )

  if (nrow(df) > 0) {
    span_scaled <- (df$span - min(df$span)) / max(1, diff(range(df$span)))
    score_scaled <- (df$score - min(df$score)) / max(1e-6, diff(range(df$score)))
    heights <- 0.12 + 0.76 * span_scaled
    lwd <- 0.8 + 1.6 * score_scaled
    alpha <- 0.75 + 0.25 * score_scaled

    for (i in seq_len(nrow(df))) {
      x1 <- df$mid1[i]
      x2 <- df$mid2[i]
      h <- heights[i]
      xx <- seq(x1, x2, length.out = 160)
      tt <- (xx - x1) / (x2 - x1)
      yy <- 4 * h * tt * (1 - tt)
      lines(xx, yy, col = adjustcolor(color, alpha.f = alpha[i]), lwd = lwd[i])
    }
  }

  segments(region_start, 0, region_end, 0, col = "#333333", lwd = 1)

  if (show_axis) {
    ticks <- seq(69400000, 70400000, by = 100000)
    axis(1, at = ticks, labels = paste0(format(ticks / 1000, trim = TRUE, scientific = FALSE), "K"),
         cex.axis = 0.7, line = 0.4, tcl = -0.25)
  }
}

veh <- read_loops(loop_files[[1]]$path)
dht2 <- read_loops(loop_files[[2]]$path)
dht24 <- read_loops(loop_files[[3]]$path)

pdf_out <- file.path(out_dir, "chr4_69351920_70544679_hichip_loops_only.pdf")
png_out <- file.path(out_dir, "chr4_69351920_70544679_hichip_loops_only.png")

draw_figure <- function() {
  layout(matrix(c(1, 2, 3), ncol = 1), heights = c(0.92, 0.58, 0.92))

  par(mar = c(0.2, 0.7, 0.2, 0.35))
  draw_arc_panel(veh, "Veh", loop_files[[1]]$color, show_axis = FALSE)

  par(mar = c(0.25, 0.7, 0.05, 0.35))
  draw_arc_panel(dht2, "DHT 2h", loop_files[[2]]$color, show_axis = FALSE)

  par(mar = c(1.9, 0.7, 0.05, 0.35))
  draw_arc_panel(dht24, "DHT 24h", loop_files[[3]]$color, show_axis = TRUE)
}

pdf(pdf_out, width = 8.8, height = 3.65, useDingbats = FALSE)
draw_figure()
dev.off()

png(png_out, width = 1900, height = 760, res = 180)
draw_figure()
dev.off()

cat("Veh loops:", nrow(veh), "\n")
cat("DHT 2h loops:", nrow(dht2), "\n")
cat("DHT 24h loops:", nrow(dht24), "\n")
cat("Wrote:", pdf_out, "\n")
cat("Wrote:", png_out, "\n")
