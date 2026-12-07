#!/usr/bin/env Rscript

# ============================================================
# Batch robust automatic plateau-change detection
#
# Handles files with no plateau changes.
#
# Input:
#   Folder containing files ending with:
#     chunks.depth.txt
#
# Each input file should contain:
#   Column 1: reference/name
#   Column 2: x-axis position
#   Column 3: y-axis value
#
# Output:
#   1. One PDF and one PNG plot per input file and contig, with a red dashed
#      vertical line at each detected plateau change
#   2. plateau_changes_by_file.tsv
#      - one row per file and contig
#   3. plateau_changes_by_change.tsv
#      - one row per detected plateau change
#   4. plateau_segments_by_file.tsv
#      - one row per plateau
#
# Usage:
#   Rscript plateau_changes.R input_folder output_folder
#
# Optional (use NA to keep the automatic value):
#   Rscript plateau_changes.R input_folder output_folder \
#       window_points min_change cluster_gap max_changes
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop(
    paste(
      "Usage:",
      "Rscript plateau_changes.R input_folder output_folder",
      "[window_points] [min_change] [cluster_gap] [max_changes]",
      "(use NA to keep the automatic value of an optional argument)"
    )
  )
}

input_folder <- args[1]
output_folder <- args[2]

arg_or_na <- function(i) {
  if (length(args) >= i && !(args[i] %in% c("", "NA", "null"))) args[i] else NA_character_
}

window_points_user <- suppressWarnings(as.integer(arg_or_na(3)))
min_change_user <- suppressWarnings(as.numeric(arg_or_na(4)))
cluster_gap_user <- suppressWarnings(as.integer(arg_or_na(5)))
max_changes <- suppressWarnings(as.integer(arg_or_na(6)))

if (is.na(max_changes) || max_changes < 1) {
  max_changes <- 20
}

# Depth files can hold several reference contigs; analyse at most this many
# (highest mean depth first), same as the depth plots in the report.
max_contigs <- 6

# -----------------------------
# Load packages
# -----------------------------
required_packages <- c("ggplot2", "data.table")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

library(ggplot2)
library(data.table)

# -----------------------------
# Helper functions
# -----------------------------
make_odd <- function(k) {
  k <- as.integer(k)

  if (k %% 2 == 0) {
    k <- k + 1
  }

  k
}

safe_mad <- function(z) {
  v <- mad(z, constant = 1.4826, na.rm = TRUE)

  if (!is.finite(v) || v == 0) {
    v <- sd(z, na.rm = TRUE)
  }

  if (!is.finite(v) || v == 0) {
    v <- 1
  }

  v
}

get_segments <- function(change_points, n) {
  change_points <- sort(unique(change_points))
  change_points <- change_points[change_points > 0 & change_points < n]

  # Important: if no change points, return one segment covering all data
  if (length(change_points) == 0) {
    return(
      data.frame(
        segment = 1,
        start = 1,
        end = n
      )
    )
  }

  starts <- c(1, change_points + 1)
  ends <- c(change_points, n)

  data.frame(
    segment = seq_along(starts),
    start = starts,
    end = ends
  )
}

merge_weak_plateaus <- function(change_points, y, min_change) {
  n <- length(y)

  change_points <- sort(unique(change_points))
  change_points <- change_points[change_points > 0 & change_points < n]

  if (length(change_points) == 0) {
    return(integer(0))
  }

  repeat {
    segments <- get_segments(change_points, n)

    plateau_medians <- sapply(seq_len(nrow(segments)), function(i) {
      median(y[segments$start[i]:segments$end[i]], na.rm = TRUE)
    })

    if (length(plateau_medians) <= 1) {
      break
    }

    adjacent_diffs <- abs(diff(plateau_medians))

    if (all(adjacent_diffs >= min_change)) {
      break
    }

    weakest <- which.min(adjacent_diffs)

    change_points <- change_points[-weakest]

    if (length(change_points) == 0) {
      break
    }
  }

  sort(change_points)
}

# -----------------------------
# Process one file
# -----------------------------
process_one_file <- function(
    input_file,
    contig,
    x,
    y,
    output_base,
    window_points_user,
    min_change_user,
    cluster_gap_user,
    max_changes
) {

  message("Processing: ", input_file, " [", contig, "]")

  valid <- complete.cases(x, y)

  x <- x[valid]
  y <- y[valid]

  ord <- order(x)

  x <- x[ord]
  y <- y[ord]

  n <- length(y)

  if (n < 30) {
    stop("Not enough valid data points.")
  }

  # -----------------------------
  # Parameters
  # -----------------------------
  if (is.na(window_points_user)) {
    window_points <- max(100, floor(n * 0.04))
  } else {
    window_points <- window_points_user
  }

  window_points <- max(20, window_points)
  window_points <- min(window_points, floor(n / 4))

  if (is.na(cluster_gap_user)) {
    cluster_gap <- max(window_points, floor(n * 0.05))
  } else {
    cluster_gap <- cluster_gap_user
  }

  cluster_gap <- max(1, cluster_gap)
  # -----------------------------
  # Smooth signal
  # -----------------------------
  smooth_window <- make_odd(max(5, floor(window_points / 5)))

  if (smooth_window >= n) {
    smooth_window <- ifelse(n %% 2 == 1, n, n - 1)
  }

  smooth_window <- make_odd(max(3, smooth_window))

  y_smooth <- runmed(
    y,
    k = smooth_window,
    endrule = "median"
  )

  # -----------------------------
  # Rolling two-sided median contrast
  # Use data.table::frollapply explicitly
  # -----------------------------
  left_median <- data.table::frollapply(
    y_smooth,
    n = window_points,
    FUN = median,
    align = "right",
    fill = NA_real_
  )

  right_start_median <- data.table::frollapply(
    y_smooth,
    n = window_points,
    FUN = median,
    align = "left",
    fill = NA_real_
  )

  right_median <- c(right_start_median[-1], NA_real_)

  delta <- right_median - left_median
  score <- abs(delta)

    # -----------------------------
  # Automatic threshold
  # -----------------------------
  valid_score <- score[is.finite(score)]

  local_noise_sd <- safe_mad(diff(y_smooth)) / sqrt(2)

  global_range <- max(y, na.rm = TRUE) - min(y, na.rm = TRUE)

  if (!is.finite(global_range) || global_range == 0) {
    global_range <- IQR(y, na.rm = TRUE)
  }

  if (!is.finite(global_range) || global_range == 0) {
    global_range <- local_noise_sd
  }

  score_median <- median(valid_score, na.rm = TRUE)
  score_mad <- safe_mad(valid_score)

  auto_min_change <- max(
    score_median + 8 * score_mad,
    8 * local_noise_sd,
    0.12 * global_range
  )

  if (is.na(min_change_user)) {
    min_change <- auto_min_change
  } else {
    min_change <- min_change_user
  }

  # -----------------------------
  # Candidate positions
  # -----------------------------
  candidate_table <- data.frame(
    index = seq_len(n),
    x = x,
    left_median = left_median,
    right_median = right_median,
    delta = delta,
    score = score
  )

  candidate_table <- candidate_table[
    is.finite(candidate_table$score) &
      candidate_table$score >= min_change,
  ]

    # -----------------------------
  # Cluster candidate positions
  # -----------------------------
  if (nrow(candidate_table) == 0) {
    change_points <- integer(0)
  } else {
    candidate_table <- candidate_table[order(candidate_table$index), ]

    cluster_id <- integer(nrow(candidate_table))
    current_cluster <- 1
    cluster_id[1] <- current_cluster

    if (nrow(candidate_table) > 1) {
      for (i in 2:nrow(candidate_table)) {
        if ((candidate_table$index[i] - candidate_table$index[i - 1]) <= cluster_gap) {
          cluster_id[i] <- current_cluster
        } else {
          current_cluster <- current_cluster + 1
          cluster_id[i] <- current_cluster
        }
      }
    }

    candidate_table$cluster <- cluster_id

    cluster_best <- do.call(
      rbind,
      lapply(split(candidate_table, candidate_table$cluster), function(z) {
        z[which.max(z$score), , drop = FALSE]
      })
    )

    cluster_best <- cluster_best[order(cluster_best$score, decreasing = TRUE), ]

    if (nrow(cluster_best) > max_changes) {
      cluster_best <- cluster_best[seq_len(max_changes), ]
    }

    change_points <- sort(cluster_best$index)
  }

  change_points_before_merge <- change_points

  # -----------------------------
  # Merge weak adjacent plateaus
  # -----------------------------
  change_points <- merge_weak_plateaus(
    change_points = change_points,
    y = y,
    min_change = min_change
  )

  # -----------------------------
  # Build plateau segments
  # This works even when change_points is empty
  # -----------------------------
  segments <- get_segments(change_points, n)

  segments$x_start <- x[segments$start]
  segments$x_end <- x[segments$end]

  segments$median_y <- sapply(seq_len(nrow(segments)), function(i) {
    median(y[segments$start[i]:segments$end[i]], na.rm = TRUE)
  })

  segments$mean_y <- sapply(seq_len(nrow(segments)), function(i) {
    mean(y[segments$start[i]:segments$end[i]], na.rm = TRUE)
  })

  segments$n_points <- segments$end - segments$start + 1

  segments$segment_id <- segments$segment
  segments$segment <- factor(segments$segment_id)

  y_range <- max(y, na.rm = TRUE) - min(y, na.rm = TRUE)

  if (!is.finite(y_range) || y_range == 0) {
    y_range <- 1
  }

  segments$x_mid <- (segments$x_start + segments$x_end) / 2
  segments$label_y <- segments$median_y + 0.04 * y_range

  segments$plateau_label <- paste0(
    "Plateau ", segments$segment_id,
    "\nmedian = ", round(segments$median_y, 1),
    "\nmean = ", round(segments$mean_y, 1)
  )

  # -----------------------------
  # Detected change table
  # Can be empty if no changes are detected
  # -----------------------------
  if (length(change_points) > 0) {
    detected <- data.frame(
      file = basename(input_file),
      contig = contig,
      change_number = seq_along(change_points),
      index = change_points,
      x_boundary = x[change_points],
      left_window_median = left_median[change_points],
      right_window_median = right_median[change_points],
      window_difference = delta[change_points],
      score = score[change_points],
      left_plateau_median = segments$median_y[seq_len(length(change_points))],
      right_plateau_median = segments$median_y[seq_len(length(change_points)) + 1],
      stringsAsFactors = FALSE
    )

    detected$plateau_difference <- detected$right_plateau_median -
      detected$left_plateau_median

    detected$direction <- ifelse(
      detected$plateau_difference > 0,
      "jump upward",
      "drop downward"
    )

    detected$n_points <- n
    detected$window_points <- window_points
    detected$smoothing_window <- smooth_window
    detected$cluster_gap <- cluster_gap
    detected$min_change_threshold <- min_change
    detected$candidate_clusters_before_merge <- length(change_points_before_merge)
    detected$final_detected_changes <- length(change_points)
  } else {
    detected <- data.frame(
      file = character(0),
      contig = character(0),
      change_number = integer(0),
      index = integer(0),
      x_boundary = numeric(0),
      left_window_median = numeric(0),
      right_window_median = numeric(0),
      window_difference = numeric(0),
      score = numeric(0),
      left_plateau_median = numeric(0),
      right_plateau_median = numeric(0),
      plateau_difference = numeric(0),
      direction = character(0),
      n_points = integer(0),
      window_points = integer(0),
      smoothing_window = integer(0),
      cluster_gap = integer(0),
      min_change_threshold = numeric(0),
      candidate_clusters_before_merge = integer(0),
      final_detected_changes = integer(0),
      stringsAsFactors = FALSE
    )
  }
  # -----------------------------
  # Per-file summary
  # Always one row per file, even if no changes
  # -----------------------------
  file_summary <- data.frame(
    file = basename(input_file),
    contig = contig,
    n_points = n,
    n_changes = length(change_points),
    n_plateaus = nrow(segments),
    min_change_threshold = min_change,
    window_points = window_points,
    smoothing_window = smooth_window,
    cluster_gap = cluster_gap,
    candidate_clusters_before_merge = length(change_points_before_merge),
    stringsAsFactors = FALSE
  )

  # -----------------------------
  # Plateau summary
  # One or more rows per file
  # If no change is detected, this will still contain one plateau
  # -----------------------------
  plateau_summary <- data.frame(
    file = basename(input_file),
    contig = contig,
    plateau_number = segments$segment_id,
    start_index = segments$start,
    end_index = segments$end,
    start_x = segments$x_start,
    end_x = segments$x_end,
    n_points = segments$n_points,
    median_y = segments$median_y,
    mean_y = segments$mean_y,
    stringsAsFactors = FALSE
  )
  # -----------------------------
  # Plot
  # -----------------------------
  plot_data <- data.frame(
    x = x,
    y = y,
    y_smooth = y_smooth
  )

  y_label_position <- max(y, na.rm = TRUE)

  p <- ggplot(plot_data, aes(x = x, y = y)) +
    geom_point(
      color = "gray35",
      size = 1.3,
      alpha = 0.75
    ) +
    geom_line(
      aes(y = y_smooth),
      color = "steelblue",
      linewidth = 0.7,
      alpha = 0.8
    ) +
    geom_segment(
      data = segments,
      aes(
        x = x_start,
        xend = x_end,
        y = median_y,
        yend = median_y,
        color = segment
      ),
      linewidth = 1.3,
      inherit.aes = FALSE
    ) +
    geom_label(
      data = segments,
      aes(
        x = x_mid,
        y = label_y,
        label = plateau_label,
        fill = segment
      ),
      color = "black",
      size = 3.1,
      alpha = 0.85,
      label.size = 0.25,
      show.legend = FALSE,
      inherit.aes = FALSE
    ) +
    labs(
      title = paste0(basename(input_file), " [", contig, "]"),
      subtitle = paste(
        "Detected",
        length(change_points),
        "change(s) | window =",
        window_points,
        "| min change =",
        signif(min_change, 4)
      ),
      x = "Position (bp)",
      y = "Depth",
      color = "Plateau"
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5),
      legend.position = "right"
    )
  # Add vertical change lines only when detected is not empty
  if (nrow(detected) > 0) {
    p <- p +
      geom_vline(
        data = detected,
        aes(xintercept = x_boundary),
        color = "red",
        linetype = "dashed",
        linewidth = 0.9,
        inherit.aes = FALSE
      ) +
      geom_text(
        data = detected,
        aes(
          x = x_boundary,
          y = y_label_position,
          label = paste0(
            change_number,
            ": ",
            direction,
            "\n",
            round(x_boundary, 1)
          )
        ),
        color = "red",
        angle = 90,
        vjust = -0.4,
        hjust = 1,
        size = 3.1,
        inherit.aes = FALSE
      )
  }

  ggsave(
    filename = paste0(output_base, ".pdf"),
    plot = p,
    width = 11,
    height = 6,
    units = "in"
  )

  ggsave(
    filename = paste0(output_base, ".png"),
    plot = p,
    width = 11,
    height = 6,
    units = "in",
    dpi = 150
  )
  message("  Plot saved to: ", output_base, ".pdf/.png")
  message("  Detected changes: ", length(change_points))

  list(
    detected = detected,
    file_summary = file_summary,
    plateau_summary = plateau_summary
  )
}
# -----------------------------
# Batch driver
# -----------------------------
if (!dir.exists(input_folder)) {
  stop(paste("Input folder does not exist:", input_folder))
}

dir.create(output_folder, showWarnings = FALSE, recursive = TRUE)

files <- sort(list.files(
  input_folder,
  pattern = "chunks\\.depth\\.txt$",
  full.names = TRUE
))

message("Found ", length(files), " files ending with chunks.depth.txt")
message("Output folder: ", output_folder)

empty_detected <- function() {
  data.frame(
    file = character(0),
    contig = character(0),
    change_number = integer(0),
    index = integer(0),
    x_boundary = numeric(0),
    left_window_median = numeric(0),
    right_window_median = numeric(0),
    window_difference = numeric(0),
    score = numeric(0),
    left_plateau_median = numeric(0),
    right_plateau_median = numeric(0),
    plateau_difference = numeric(0),
    direction = character(0),
    stringsAsFactors = FALSE
  )
}

empty_file_summary <- function() {
  data.frame(
    file = character(0),
    contig = character(0),
    n_points = integer(0),
    n_changes = integer(0),
    n_plateaus = integer(0),
    min_change_threshold = numeric(0),
    window_points = integer(0),
    smoothing_window = integer(0),
    cluster_gap = integer(0),
    candidate_clusters_before_merge = integer(0),
    stringsAsFactors = FALSE
  )
}
empty_plateau_summary <- function() {
  data.frame(
    file = character(0),
    contig = character(0),
    plateau_number = integer(0),
    start_index = integer(0),
    end_index = integer(0),
    start_x = numeric(0),
    end_x = numeric(0),
    n_points = integer(0),
    median_y = numeric(0),
    mean_y = numeric(0),
    stringsAsFactors = FALSE
  )
}

failed_result <- function(f, contig, msg) {
  fs <- data.frame(
    file = basename(f),
    contig = contig,
    n_points = NA_integer_,
    n_changes = NA_integer_,
    n_plateaus = NA_integer_,
    min_change_threshold = NA_real_,
    window_points = NA_integer_,
    smoothing_window = NA_integer_,
    cluster_gap = NA_integer_,
    candidate_clusters_before_merge = NA_integer_,
    error = msg,
    stringsAsFactors = FALSE
  )

  list(
    detected = empty_detected(),
    file_summary = fs,
    plateau_summary = empty_plateau_summary()
  )
}

all_detected <- list()
all_file_summaries <- list()
all_plateau_summaries <- list()
for (f in files) {

  dat <- tryCatch(
    read.table(
      f,
      header = FALSE,
      sep = "\t",
      stringsAsFactors = FALSE,
      comment.char = "",
      quote = ""
    ),
    error = function(e) NULL
  )

  if (is.null(dat) || ncol(dat) < 3) {
    message("  ERROR processing file: ", basename(f), " (empty or fewer than 3 columns)")
    res <- failed_result(f, NA_character_, "empty file or fewer than three columns")
    key <- basename(f)
    all_detected[[key]] <- res$detected
    all_file_summaries[[key]] <- res$file_summary
    all_plateau_summaries[[key]] <- res$plateau_summary
    next
  }

  dat[[2]] <- suppressWarnings(as.numeric(dat[[2]]))
  dat[[3]] <- suppressWarnings(as.numeric(dat[[3]]))

  # Highest mean depth first, at most max_contigs contigs per file
  contig_means <- sort(tapply(dat[[3]], dat[[1]], mean, na.rm = TRUE), decreasing = TRUE)
  contigs <- names(contig_means)[seq_len(min(max_contigs, length(contig_means)))]

  for (ctg in contigs) {

    sub <- dat[dat[[1]] == ctg, , drop = FALSE]
    key <- paste(basename(f), ctg, sep = "|")

    output_base <- file.path(
      output_folder,
      paste0(basename(f), ".", gsub("[^A-Za-z0-9_.-]", "_", ctg), ".plateau_changes")
    )

    res <- tryCatch(
      {
        process_one_file(
          input_file = f,
          contig = ctg,
          x = sub[[2]],
          y = sub[[3]],
          output_base = output_base,
          window_points_user = window_points_user,
          min_change_user = min_change_user,
          cluster_gap_user = cluster_gap_user,
          max_changes = max_changes
        )
      },
      error = function(e) {
        message("  ERROR processing file: ", basename(f), " [", ctg, "]")
        message("  Error message: ", e$message)
        failed_result(f, ctg, e$message)
      }
    )

    all_detected[[key]] <- res$detected
    all_file_summaries[[key]] <- res$file_summary
    all_plateau_summaries[[key]] <- res$plateau_summary
  }
}

detected_dt <- data.table::rbindlist(c(list(empty_detected()), all_detected), fill = TRUE)
file_summary_dt <- data.table::rbindlist(c(list(empty_file_summary()), all_file_summaries), fill = TRUE)
plateau_summary_dt <- data.table::rbindlist(c(list(empty_plateau_summary()), all_plateau_summaries), fill = TRUE)
# -----------------------------
# Write output TSV files
# Always written, with header only when there are no depth files
# -----------------------------
file_summary_tsv <- file.path(
  output_folder,
  "plateau_changes_by_file.tsv"
)

change_summary_tsv <- file.path(
  output_folder,
  "plateau_changes_by_change.tsv"
)

plateau_summary_tsv <- file.path(
  output_folder,
  "plateau_segments_by_file.tsv"
)

data.table::fwrite(
  file_summary_dt,
  file_summary_tsv,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

data.table::fwrite(
  detected_dt,
  change_summary_tsv,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

data.table::fwrite(
  plateau_summary_dt,
  plateau_summary_tsv,
  sep = "\t",
  quote = FALSE,
  na = "NA"
)

message("")
message("Batch plateau-change detection complete.")
message("Per-file summary written to: ", file_summary_tsv)
message("Per-change summary written to: ", change_summary_tsv)
message("Plateau segment summary written to: ", plateau_summary_tsv)
message("PDF and PNG plots written to: ", output_folder)
