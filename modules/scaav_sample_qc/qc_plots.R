#!/usr/bin/env Rscript

# Sample-level QC plots and summary for the final report.
#
# Usage:
#   Rscript qc_plots.R sample_id aav_length read_lengths.txt fullAAV.depth.txt out_dir
#
# Output (in out_dir):
#   <sid>.qc.01_all_read_lengths.png
#   <sid>.qc.02_filtered_read_lengths.png
#   <sid>.qc.03_fullAAV_depth.png
#   <sid>.qc_summary.tsv   (columns: metric, value)

args <- commandArgs(trailingOnly = TRUE)

sid <- args[1]
aav_length <- suppressWarnings(as.numeric(args[2]))
read_lengths_file <- args[3]
depth_file <- args[4]
out_dir <- args[5]

if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
}

col_bar <- "#4C78A8"
col_line <- "#1F3A5F"

plot_read_length_histogram <- function(
  read_lengths,
  output_png,
  title_text,
  xlab_text = "Read length (bp)",
  subset_label = NULL,
  force_xlim = NULL
) {
  read_lengths <- read_lengths[is.finite(read_lengths) & read_lengths > 0]

  png(output_png, width = 1400, height = 800, res = 150)
  par(mar = c(4.5, 4.5, 3, 1), las = 1)

  if (length(read_lengths) == 0) {
    plot.new()
    title(main = title_text)

    if (!is.null(subset_label)) {
      text(0.5, 0.55, "No reads found in this range", cex = 1.2)
      text(0.5, 0.45, subset_label, cex = 0.9)
    } else {
      text(0.5, 0.55, "No read lengths found", cex = 1.2)
      text(0.5, 0.45, paste("Checked file:", basename(read_lengths_file)), cex = 0.8)
    }

    dev.off()
    return(invisible(NULL))
  }
  n_reads <- length(read_lengths)

  min_len <- min(read_lengths)
  max_len <- max(read_lengths)

  xlim_use <- c(min_len, max_len)

  if (!is.null(force_xlim)) {
    xlim_force <- suppressWarnings(as.numeric(force_xlim))

    if (
      length(xlim_force) == 2 &&
      all(is.finite(xlim_force)) &&
      xlim_force[2] > xlim_force[1]
    ) {
      xlim_use <- xlim_force
    }
  }

  if (xlim_use[2] <= xlim_use[1]) {
    xlim_use <- c(min_len - 0.5, max_len + 0.5)
  }

  n_bins <- min(100, max(20, ceiling(sqrt(n_reads))))

  breaks_use <- seq(
    from = xlim_use[1],
    to = xlim_use[2],
    length.out = n_bins + 1
  )

  hist_obj <- hist(
    read_lengths,
    breaks = breaks_use,
    plot = FALSE,
    include.lowest = TRUE,
    right = TRUE
  )

  y_max <- max(hist_obj$counts, na.rm = TRUE)

  if (!is.finite(y_max) || y_max <= 0) {
    y_max <- 1
  }
  plot(
    NA,
    NA,
    xlim = xlim_use,
    ylim = c(0, y_max * 1.15),
    main = title_text,
    xlab = xlab_text,
    ylab = "Read count",
    xaxs = "i",
    yaxs = "i",
    cex.main = 1
  )

  grid(col = "gray90", lty = 1)

  rect(
    xleft = hist_obj$breaks[-length(hist_obj$breaks)],
    ybottom = 0,
    xright = hist_obj$breaks[-1],
    ytop = hist_obj$counts,
    col = col_bar,
    border = "white"
  )

  abline(h = 0, col = "gray30")
  box(col = "gray60")

  legend_text <- c(
    paste("Reads:", format(n_reads, big.mark = ",")),
    paste("Minimum:", round(min_len, 1)),
    paste("Median:", round(median(read_lengths), 1)),
    paste("Mean:", round(mean(read_lengths), 1)),
    paste("Maximum:", round(max_len, 1))
  )

  if (!is.null(subset_label)) {
    legend_text <- c(subset_label, legend_text)
  }

  legend(
    "topright",
    legend = legend_text,
    bty = "n",
    cex = 0.85
  )

  dev.off()
  invisible(NULL)
}
read_lengths <- tryCatch(
  scan(read_lengths_file, what = numeric(), quiet = TRUE),
  error = function(e) numeric(0)
)

read_lengths <- read_lengths[is.finite(read_lengths) & read_lengths > 0]

# QC plot 1:
# All read length histogram.
plot_read_length_histogram(
  read_lengths = read_lengths,
  output_png = file.path(out_dir, paste0(sid, ".qc.01_all_read_lengths.png")),
  title_text = paste("All read lengths:", sid)
)

# QC plot 2:
# Read length histogram after excluding [aav_length - 200, aav_length + 200].
filter_lower <- NA_real_
filter_upper <- NA_real_
n_in_window <- NA_integer_

filtered_png <- file.path(out_dir, paste0(sid, ".qc.02_filtered_read_lengths.png"))

if (!is.finite(aav_length)) {
  png(filtered_png, width = 1400, height = 800, res = 150)
  plot.new()
  title(main = paste("Filtered read lengths:", sid))
  text(0.5, 0.6, "Invalid aav_length", cex = 1.2)
  dev.off()
} else if (length(read_lengths) == 0) {
  plot_read_length_histogram(
    read_lengths = numeric(0),
    output_png = filtered_png,
    title_text = paste("Filtered read lengths:", sid)
  )
} else {
  filter_lower <- max(0, aav_length - 200)
  filter_upper <- aav_length + 200
  max_len_all <- max(read_lengths, na.rm = TRUE)

  in_window <- read_lengths >= filter_lower & read_lengths <= filter_upper
  n_in_window <- sum(in_window)
  plot_read_length_histogram(
    read_lengths = read_lengths[!in_window],
    output_png = filtered_png,
    title_text = paste("Read lengths excluding AAV length +/- 200 bp:", sid),
    subset_label = paste0(
      "Excluded: ",
      round(filter_lower, 1),
      " to ",
      round(filter_upper, 1),
      " bp"
    ),
    force_xlim = c(0, max_len_all)
  )
}

# QC plot 3:
# Full AAV depth versus position.
depth_df <- tryCatch(
  read.table(
    depth_file,
    header = FALSE,
    col.names = c("reference", "position", "depth"),
    stringsAsFactors = FALSE
  ),
  error = function(e) data.frame()
)

png(
  file.path(out_dir, paste0(sid, ".qc.03_fullAAV_depth.png")),
  width = 1400,
  height = 800,
  res = 150
)
par(mar = c(4.5, 4.5, 3, 1), las = 1)

mean_depth <- NA_real_
max_depth <- NA_real_
pct_covered <- NA_real_

if (nrow(depth_df) > 0) {
  depth_df$position <- suppressWarnings(as.numeric(depth_df$position))
  depth_df$depth <- suppressWarnings(as.numeric(depth_df$depth))

  depth_df <- depth_df[
    is.finite(depth_df$position) &
    is.finite(depth_df$depth),
    ,
    drop = FALSE
  ]
}
if (nrow(depth_df) > 0) {
  refs <- unique(depth_df$reference)

  y_max <- max(depth_df$depth, na.rm = TRUE)

  mean_depth <- mean(depth_df$depth)
  max_depth <- y_max
  pct_covered <- 100 * mean(depth_df$depth > 0)

  if (!is.finite(y_max) || y_max <= 0) {
    y_max <- 1
  }

  y_lim <- c(0, y_max * 1.05)

  if (length(refs) == 1) {
    plot(
      depth_df$position,
      depth_df$depth,
      type = "l",
      col = col_line,
      lwd = 1,
      ylim = y_lim,
      main = paste("Full AAV depth:", sid),
      xlab = paste("Position on", refs[1], "(bp)"),
      ylab = "Depth",
      cex.main = 1
    )
  } else {
    ref_lengths <- tapply(depth_df$position, depth_df$reference, max)
    ref_lengths <- ref_lengths[refs]

    offsets <- cumsum(c(0, head(ref_lengths, -1)))
    names(offsets) <- refs

    depth_df$cumulative_position <- depth_df$position + offsets[depth_df$reference]
    axis_centers <- offsets + ref_lengths / 2

    plot(
      depth_df$cumulative_position,
      depth_df$depth,
      type = "l",
      col = col_line,
      lwd = 1,
      xaxt = "n",
      ylim = y_lim,
      main = paste("Full AAV depth:", sid),
      xlab = "Reference position (bp)",
      ylab = "Depth",
      cex.main = 1
    )
    axis(
      side = 1,
      at = axis_centers,
      labels = refs,
      las = 2,
      cex.axis = 0.7
    )

    abline(
      v = offsets[-1],
      col = "gray60",
      lty = 2
    )
  }

  grid(col = "gray90", lty = 1)
} else {
  plot.new()
  title(main = paste("Full AAV depth:", sid))
  text(0.5, 0.5, "No depth data found")
}

dev.off()
# QC summary table used by the final report.
fmt <- function(x, digits = 1) {
  if (length(x) == 0 || !is.finite(x)) {
    return("NA")
  }
  format(round(x, digits), big.mark = ",", nsmall = 0, scientific = FALSE, trim = TRUE)
}

has_reads <- length(read_lengths) > 0

summary_df <- data.frame(
  metric = c(
    "AAV length (bp)",
    "Reads with length available",
    "Minimum read length (bp)",
    "Median read length (bp)",
    "Mean read length (bp)",
    "Maximum read length (bp)",
    "Reads within AAV length +/- 200 bp",
    "Reads within AAV length +/- 200 bp (%)",
    "Mean depth on full AAV reference",
    "Maximum depth on full AAV reference",
    "Reference positions covered (%)"
  ),
  value = c(
    fmt(aav_length, 0),
    fmt(length(read_lengths), 0),
    if (has_reads) fmt(min(read_lengths)) else "NA",
    if (has_reads) fmt(median(read_lengths)) else "NA",
    if (has_reads) fmt(mean(read_lengths)) else "NA",
    if (has_reads) fmt(max(read_lengths)) else "NA",
    fmt(n_in_window, 0),
    if (has_reads && is.finite(n_in_window)) fmt(100 * n_in_window / length(read_lengths), 1) else "NA",
    fmt(mean_depth, 1),
    fmt(max_depth, 0),
    fmt(pct_covered, 1)
  ),
  stringsAsFactors = FALSE
)

write.table(
  summary_df,
  file.path(out_dir, paste0(sid, ".qc_summary.tsv")),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
