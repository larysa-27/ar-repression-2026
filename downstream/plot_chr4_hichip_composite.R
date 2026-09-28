#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(png)
})

base_dir <- "${PROJECT_ROOT}"
hichip_dir <- file.path(base_dir, "HI-ChIP", "GSE172498_RAW")
bw_plot_dir <- file.path(base_dir, "BW", "plots", "output_three_tracks")
out_dir <- file.path(base_dir, "HI-ChIP", "plots")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

chrom <- "chr4"
region_start <- 69351920
region_end <- 70544679
highlight_start <- 69505396
highlight_end <- 69544297

loop_files <- list(
  list(
    path = file.path(hichip_dir, "GSM5257995_VCaP_H3K27ac_HiChIP_Veh_significant_loops.txt.gz"),
    label = "Veh",
    color = "#1a26ff"
  ),
  list(
    path = file.path(hichip_dir, "GSM5257996_VCaP_H3K27ac_HiChIP_DHT_2hr_significant_loops.txt.gz"),
    label = "DHT 2h",
    color = "#f39c12"
  ),
  list(
    path = file.path(hichip_dir, "GSM5257997_VCaP_H3K27ac_HiChIP_DHT_24hr_significant_loops.txt.gz"),
    label = "DHT 24h",
    color = "#ff2b2b"
  )
)

signal_png_path <- file.path(bw_plot_dir, "chr4_69351920_70544679.signal_only.png")
genes_png_path <- file.path(bw_plot_dir, "chr4_69351920_70544679.genes_only.png")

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

crop_png <- function(img, left = 1, right = dim(img)[2], top = 1, bottom = dim(img)[1]) {
  img[top:bottom, left:right, , drop = FALSE]
}

trim_rows <- function(img, threshold = 0.995, pad = 8) {
  nonwhite <- apply(img[, , 1:3, drop = FALSE], 1, function(row) any(row < threshold))
  idx <- which(nonwhite)
  if (!length(idx)) {
    return(img)
  }
  top <- max(1, min(idx) - pad)
  bottom <- min(dim(img)[1], max(idx) + pad)
  img[top:bottom, , , drop = FALSE]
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

  rect(
    xleft = highlight_start,
    ybottom = 0,
    xright = highlight_end,
    ytop = 1,
    col = adjustcolor("#f08080", alpha.f = 0.35),
    border = NA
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

  box(lwd = 1.2)
  text(region_end - 0.02 * (region_end - region_start), 0.8, label,
       adj = c(1, 0.5), cex = 1.45, font = 2)

  if (show_axis) {
    ticks <- seq(69400000, 70400000, by = 100000)
    axis(1, at = ticks, labels = paste0(format(ticks / 1000, trim = TRUE, scientific = FALSE), "K"),
         cex.axis = 0.7, line = -0.5, tcl = -0.25)
  }
}

draw_raster_panel <- function(img, xpad_left = 0.02, xpad_right = 0.98, ypad_bottom = 0.02, ypad_top = 0.98) {
  plot.new()
  usr <- par("usr")
  rasterImage(img, usr[1] + xpad_left, usr[3] + ypad_bottom, usr[1] + xpad_right, usr[3] + ypad_top)
}

veh <- read_loops(loop_files[[1]]$path)
dht2 <- read_loops(loop_files[[2]]$path)
dht24 <- read_loops(loop_files[[3]]$path)

signal_png <- readPNG(signal_png_path)
genes_png <- readPNG(genes_png_path)

# Crop fixed side margins to remove pyGenomeTracks padding and axis labels while preserving alignment.
signal_png <- crop_png(signal_png, left = 90, right = dim(signal_png)[2] - 10)
genes_png <- crop_png(genes_png, left = 90, right = dim(genes_png)[2] - 10)
signal_png <- trim_rows(signal_png, pad = 6)
genes_png <- trim_rows(genes_png, pad = 6)

pdf_out <- file.path(out_dir, "chr4_69351920_70544679_hichip_composite.pdf")
png_out <- file.path(out_dir, "chr4_69351920_70544679_hichip_composite.png")

draw_figure <- function() {
  layout(
    matrix(c(1, 2, 3, 4, 5), ncol = 1),
    heights = c(1.18, 0.68, 1.1, 0.42, 1.12)
  )

  par(mar = c(0.8, 1.2, 1.6, 0.8))
  draw_arc_panel(veh, "Veh", loop_files[[1]]$color, show_axis = FALSE)
  mtext("H3K27Ac Hi-ChIP VCaP", side = 3, adj = 0.01, cex = 1.35, font = 2, line = 0.15)

  par(mar = c(0.5, 1.2, 0.2, 0.8))
  draw_arc_panel(dht2, "DHT 2h", loop_files[[2]]$color, show_axis = FALSE)

  par(mar = c(1.6, 1.2, 0.2, 0.8))
  draw_arc_panel(dht24, "DHT 24h", loop_files[[3]]$color, show_axis = TRUE)

  par(mar = c(0.2, 0.2, 0.2, 0.2))
  draw_raster_panel(genes_png, xpad_left = 0.02, xpad_right = 0.98, ypad_bottom = 0.08, ypad_top = 0.95)

  par(mar = c(0.8, 0.2, 0.8, 0.2))
  draw_raster_panel(signal_png, xpad_left = 0.02, xpad_right = 0.98, ypad_bottom = 0.02, ypad_top = 0.98)
  mtext("H3K27Ac ChIP-seq VCaP", side = 3, adj = 0.01, cex = 1.25, font = 2, line = 0.2)
  text(0.03, 0.78, "ENZ 48h", xpd = NA, adj = c(0, 0.5), cex = 1.2, font = 2)
  text(0.03, 0.47, "ENZ 48h + DHT 6h", xpd = NA, adj = c(0, 0.5), cex = 1.2, font = 2)
  text(0.03, 0.16, "ENZ 48h + DHT 24h", xpd = NA, adj = c(0, 0.5), cex = 1.2, font = 2)
  rect(0.02, 0.0, 0.42, 0.12, col = adjustcolor("#f1d4cf", alpha.f = 0.85), border = NA, xpd = NA)
  text(0.03, 0.055, "chr4: 69,351,920-70,544,679", adj = c(0, 0.5), cex = 1.25, font = 2, col = "#b08f8a", xpd = NA)
}

pdf(pdf_out, width = 8.8, height = 7.6, useDingbats = FALSE)
draw_figure()
dev.off()

png(png_out, width = 1900, height = 1600, res = 180)
draw_figure()
dev.off()

cat("Wrote:", pdf_out, "\n")
cat("Wrote:", png_out, "\n")
