#!/usr/bin/env Rscript

base_dir <- "${PROJECT_ROOT}"
bed_path <- file.path(base_dir, "BW", "plots", "output_three_tracks", "chr4_69351920_70544679.genes_in_region_representative.bed")
out_dir <- file.path(base_dir, "HI-ChIP", "plots")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

chrom <- "chr4"
region_start <- 69351920
region_end <- 70544679

read_bed12 <- function(path) {
  x <- read.delim(path, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  colnames(x) <- c(
    "chrom", "start", "end", "name", "score", "strand",
    "thickStart", "thickEnd", "itemRgb", "blockCount", "blockSizes", "blockStarts"
  )
  x <- subset(x, chrom == get("chrom", envir = .GlobalEnv))
  x$start <- as.integer(x$start)
  x$end <- as.integer(x$end)
  x$blockCount <- as.integer(x$blockCount)
  x
}

parse_blocks <- function(start, block_sizes, block_starts) {
  sizes <- as.integer(strsplit(block_sizes, ",", fixed = TRUE)[[1]])
  starts <- as.integer(strsplit(block_starts, ",", fixed = TRUE)[[1]])
  keep <- !(is.na(sizes) | is.na(starts))
  sizes <- sizes[keep]
  starts <- starts[keep]
  data.frame(
    exon_start = start + starts,
    exon_end = start + starts + sizes
  )
}

assign_rows <- function(df, gap_bp = 15000L) {
  ord <- order(df$start, df$end)
  df <- df[ord, ]
  row_last_end <- integer()
  assigned <- integer(nrow(df))

  for (i in seq_len(nrow(df))) {
    placed <- FALSE
    for (r in seq_along(row_last_end)) {
      if (df$start[i] > row_last_end[r] + gap_bp) {
        assigned[i] <- r
        row_last_end[r] <- df$end[i]
        placed <- TRUE
        break
      }
    }
    if (!placed) {
      row_last_end <- c(row_last_end, df$end[i])
      assigned[i] <- length(row_last_end)
    }
  }

  df$row <- assigned
  df
}

genes <- read_bed12(bed_path)
genes <- genes[order(genes$start, genes$end), ]
genes <- assign_rows(genes, gap_bp = 22000L)

pdf_out <- file.path(out_dir, "chr4_69351920_70544679_gene_panel.pdf")
png_out <- file.path(out_dir, "chr4_69351920_70544679_gene_panel.png")

draw_gene_panel <- function() {
  n_rows <- max(genes$row)
  plot(
    NA,
    xlim = c(region_start, region_end),
    ylim = c(0.4, n_rows + 0.95),
    xaxs = "i",
    yaxs = "i",
    xaxt = "n",
    yaxt = "n",
    xlab = "",
    ylab = "",
    bty = "n"
  )

  for (i in seq_len(nrow(genes))) {
    g <- genes[i, ]
    y <- n_rows - g$row + 1
    exons <- parse_blocks(g$start, g$blockSizes, g$blockStarts)

    segments(g$start, y, g$end, y, col = "#333333", lwd = 1)

    if (g$strand == "+") {
      arrow_pos <- seq(g$start + 6000, g$end - 6000, by = 12000)
      if (length(arrow_pos)) {
        arrows(arrow_pos - 2500, rep(y, length(arrow_pos)), arrow_pos, rep(y, length(arrow_pos)),
               length = 0.05, lwd = 0.8, col = "#333333")
      }
    } else {
      arrow_pos <- seq(g$start + 6000, g$end - 6000, by = 12000)
      if (length(arrow_pos)) {
        arrows(arrow_pos + 2500, rep(y, length(arrow_pos)), arrow_pos, rep(y, length(arrow_pos)),
               length = 0.05, lwd = 0.8, col = "#333333")
      }
    }

    for (j in seq_len(nrow(exons))) {
      rect(exons$exon_start[j], y - 0.13, exons$exon_end[j], y + 0.13,
           col = "#2E7D9A", border = NA)
    }

    label_x <- min(max(g$start, region_start + 2500), region_end - 35000)
    text(label_x, y + 0.22, labels = g$name, adj = c(0, 0), cex = 0.95, xpd = NA)
  }
}

pdf(pdf_out, width = 8.8, height = 2.5, useDingbats = FALSE)
par(mar = c(0.15, 0.35, 0.15, 0.25))
draw_gene_panel()
dev.off()

png(png_out, width = 1900, height = 520, res = 180)
par(mar = c(0.15, 0.35, 0.15, 0.25))
draw_gene_panel()
dev.off()

cat("Genes:", nrow(genes), "\n")
cat("Wrote:", pdf_out, "\n")
cat("Wrote:", png_out, "\n")
