#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 7) {
  stop(
    paste(
      "Usage:",
      "Rscript peak_detection.R",
      "<lengths_txt>",
      "<output_kde_tsv>",
      "<output_kde_png>",
      "<kde_min_scales>",
      "<kde_grid_n>",
      "<kde_prom_frac>",
      "<kde_merge_frac>"
    )
  )
}

lengths_file <- args[1]
output_tsv <- args[2]
output_png <- args[3]
kde_min_scales <- as.integer(args[4])
kde_grid_n <- as.integer(args[5])
kde_prom_frac <- as.numeric(args[6])
kde_merge_frac <- as.numeric(args[7])

if (!is.finite(kde_min_scales) || kde_min_scales < 1) {
  stop("kde_min_scales must be a positive integer")
}

if (!is.finite(kde_grid_n) || kde_grid_n < 32) {
  stop("kde_grid_n must be an integer >= 32")
}

if (!is.finite(kde_prom_frac) || kde_prom_frac < 0) {
  stop("kde_prom_frac must be numeric and >= 0")
}

if (!is.finite(kde_merge_frac) || kde_merge_frac < 0) {
  stop("kde_merge_frac must be numeric and >= 0")
}
write_empty <- function() {
  out <- data.frame(
    peak_id = integer(0),
    peak_position = numeric(0),
    peak_density = numeric(0),
    base_bandwidth = numeric(0)
  )

  write.table(
    out,
    file = output_tsv,
    sep = "\t",
    quote = FALSE,
    row.names = FALSE,
    col.names = TRUE
  )
}

plot_empty <- function(message_text) {
  png(output_png, width = 1000, height = 700)
  plot.new()
  title(main = "KDE peak detection")
  text(0.5, 0.5, message_text, cex = 1.2)
  dev.off()
}

find_local_maxima <- function(y) {
  n <- length(y)

  if (n < 3) {
    return(integer(0))
  }

  idx <- integer(0)

  for (i in 2:(n - 1)) {
    if (
      is.finite(y[i]) &&
      is.finite(y[i - 1]) &&
      is.finite(y[i + 1]) &&
      y[i] >= y[i - 1] &&
      y[i] > y[i + 1]
    ) {
      idx <- c(idx, i)
    }
  }

  idx
}

estimate_prominence <- function(y, peak_idx) {
  n <- length(y)
  prom <- numeric(length(peak_idx))

  for (k in seq_along(peak_idx)) {
    p <- peak_idx[k]
    peak_height <- y[p]

    left_min <- peak_height
    if (p > 1) {
      for (i in seq(p - 1, 1)) {
        left_min <- min(left_min, y[i], na.rm = TRUE)

        if (y[i] > peak_height) {
          break
        }
      }
    }

    right_min <- peak_height
    if (p < n) {
      for (i in seq(p + 1, n)) {
        right_min <- min(right_min, y[i], na.rm = TRUE)

        if (y[i] > peak_height) {
          break
        }
      }
    }

    valley_height <- max(left_min, right_min, na.rm = TRUE)
    this_prom <- peak_height - valley_height

    if (!is.finite(this_prom) || this_prom < 0) {
      this_prom <- 0
    }

    prom[k] <- this_prom
  }

  prom
}
merge_close_peaks <- function(peaks_df, merge_distance) {
  if (nrow(peaks_df) <= 1) {
    return(peaks_df)
  }

  peaks_df <- peaks_df[order(peaks_df$peak_position), , drop = FALSE]

  merged <- peaks_df[1, , drop = FALSE]

  for (i in 2:nrow(peaks_df)) {
    current <- peaks_df[i, , drop = FALSE]
    last_idx <- nrow(merged)

    dist <- abs(current$peak_position - merged$peak_position[last_idx])

    if (dist <= merge_distance) {
      if (current$peak_density > merged$peak_density[last_idx]) {
        merged[last_idx, ] <- current
      }
    } else {
      merged <- rbind(merged, current)
    }
  }

  rownames(merged) <- NULL
  merged
}

x <- tryCatch(
  scan(lengths_file, what = numeric(), quiet = TRUE),
  error = function(e) numeric(0)
)

x <- x[is.finite(x) & x >= 0]

if (length(x) < 2) {
  write_empty()
  plot_empty("Need at least 2 finite fragment lengths")
  quit(status = 0)
}

data_range <- range(x)
range_width <- diff(data_range)

if (!is.finite(range_width) || range_width <= 0) {
  range_width <- max(1, data_range[2])
}

from_x <- max(0, data_range[1] - 0.05 * range_width)
to_x <- data_range[2] + 0.05 * range_width
base_density <- density(
  x,
  n = kde_grid_n,
  from = from_x,
  to = to_x
)

base_bandwidth <- base_density$bw

d <- density(
  x,
  bw = base_bandwidth,
  n = kde_grid_n,
  from = from_x,
  to = to_x
)

kde_x <- d$x
kde_y <- d$y

candidate_idx <- find_local_maxima(kde_y)

if (length(candidate_idx) == 0) {
  write_empty()

  png(output_png, width = 1000, height = 700)
  hist(
    x,
    breaks = "FD",
    probability = TRUE,
    col = "gray85",
    border = "white",
    main = "KDE peak detection: no local maxima",
    xlab = "Fragment length",
    ylab = "Density"
  )
  lines(kde_x, kde_y, col = "navy", lwd = 2)
  legend(
    "topright",
    legend = c(
      paste("n =", length(x)),
      paste("base bandwidth =", signif(base_bandwidth, 4)),
      "No peaks detected"
    ),
    bty = "n"
  )
  dev.off()

  quit(status = 0)
}
prominences <- estimate_prominence(kde_y, candidate_idx)

max_density <- max(kde_y, na.rm = TRUE)

if (!is.finite(max_density) || max_density <= 0) {
  max_density <- 1
}

prominence_cutoff <- kde_prom_frac * max_density

keep <- prominences >= prominence_cutoff

candidate_idx <- candidate_idx[keep]
prominences <- prominences[keep]

if (length(candidate_idx) == 0) {
  write_empty()

  png(output_png, width = 1000, height = 700)
  hist(
    x,
    breaks = "FD",
    probability = TRUE,
    col = "gray85",
    border = "white",
    main = "KDE peak detection: no peaks above prominence cutoff",
    xlab = "Fragment length",
    ylab = "Density"
  )
  lines(kde_x, kde_y, col = "navy", lwd = 2)
  legend(
    "topright",
    legend = c(
      paste("n =", length(x)),
      paste("prominence cutoff =", signif(prominence_cutoff, 4)),
      paste("base bandwidth =", signif(base_bandwidth, 4))
    ),
    bty = "n"
  )
  dev.off()

  quit(status = 0)
}

scale_adjustments <- c(0.5, 0.75, 1.0, 1.25, 1.5)
support_counts <- integer(length(candidate_idx))
merge_tolerance <- max(1, range_width * kde_merge_frac)

for (s in seq_along(scale_adjustments)) {
  bw_s <- base_bandwidth * scale_adjustments[s]

  if (!is.finite(bw_s) || bw_s <= 0) {
    next
  }

  d_s <- density(
    x,
    bw = bw_s,
    n = kde_grid_n,
    from = from_x,
    to = to_x
  )

  idx_s <- find_local_maxima(d_s$y)

  if (length(idx_s) == 0) {
    next
  }

  pos_s <- d_s$x[idx_s]

  for (j in seq_along(candidate_idx)) {
    peak_pos <- kde_x[candidate_idx[j]]

    if (any(abs(pos_s - peak_pos) <= merge_tolerance)) {
      support_counts[j] <- support_counts[j] + 1
    }
  }
}

scale_keep <- support_counts >= kde_min_scales

candidate_idx <- candidate_idx[scale_keep]
prominences <- prominences[scale_keep]
support_counts <- support_counts[scale_keep]
if (length(candidate_idx) == 0) {
  write_empty()

  png(output_png, width = 1000, height = 700)
  hist(
    x,
    breaks = "FD",
    probability = TRUE,
    col = "gray85",
    border = "white",
    main = "KDE peak detection: no peaks passed multi-scale filter",
    xlab = "Fragment length",
    ylab = "Density"
  )
  lines(kde_x, kde_y, col = "navy", lwd = 2)
  legend(
    "topright",
    legend = c(
      paste("n =", length(x)),
      paste("kde_min_scales =", kde_min_scales),
      paste("base bandwidth =", signif(base_bandwidth, 4))
    ),
    bty = "n"
  )
  dev.off()

  quit(status = 0)
}

peaks_df <- data.frame(
  peak_position = kde_x[candidate_idx],
  peak_density = kde_y[candidate_idx],
  base_bandwidth = base_bandwidth,
  prominence = prominences,
  scale_support = support_counts
)

merge_distance <- range_width * kde_merge_frac

if (!is.finite(merge_distance) || merge_distance < 0) {
  merge_distance <- 0
}

peaks_df <- merge_close_peaks(peaks_df, merge_distance)

peaks_df <- peaks_df[order(peaks_df$peak_density, decreasing = TRUE), , drop = FALSE]
peaks_df$peak_id <- seq_len(nrow(peaks_df))
output_df <- peaks_df[
  ,
  c(
    "peak_id",
    "peak_position",
    "peak_density",
    "base_bandwidth"
  ),
  drop = FALSE
]

write.table(
  output_df,
  file = output_tsv,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

png(output_png, width = 1000, height = 700)

hist_info <- hist(
  x,
  breaks = "FD",
  probability = TRUE,
  plot = FALSE
)

y_max <- max(
  hist_info$density,
  kde_y,
  output_df$peak_density,
  na.rm = TRUE
)

if (!is.finite(y_max) || y_max <= 0) {
  y_max <- 1
}
hist(
  x,
  breaks = "FD",
  probability = TRUE,
  col = "gray85",
  border = "white",
  main = "KDE peak detection",
  xlab = "Fragment length",
  ylab = "Density",
  ylim = c(0, y_max * 1.2)
)

lines(kde_x, kde_y, col = "navy", lwd = 2)
rug(x, col = "gray40")

abline(
  v = output_df$peak_position,
  col = "red",
  lty = 2,
  lwd = 2
)

points(
  output_df$peak_position,
  output_df$peak_density,
  pch = 19,
  col = "red",
  cex = 1.2
)
text(
  output_df$peak_position,
  output_df$peak_density,
  labels = paste0(
    "P",
    output_df$peak_id,
    "\n",
    round(output_df$peak_position, 1)
  ),
  pos = 3,
  cex = 0.8,
  col = "red"
)

legend(
  "topright",
  legend = c(
    paste("n =", length(x)),
    paste("base bandwidth =", signif(base_bandwidth, 4)),
    paste("grid n =", kde_grid_n),
    paste("prom frac =", kde_prom_frac),
    paste("merge frac =", kde_merge_frac),
    paste("min scales =", kde_min_scales),
    paste("peaks =", nrow(output_df))
  ),
  bty = "n"
)

dev.off()
