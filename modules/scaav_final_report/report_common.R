# Shared helpers for report_html.R and report_pdf.R
#
# Report directory layout (report_<sample_id>/):
#   qc/        total reads, QC summary and QC plots          (section 1)
#   blast/     BLAST hit-count summary                       (section 2)
#   peaks/     peak table, KDE plots, extraction summary     (sections 3 and 4)
#   depth/     depth files of the partials
#   plots/     depth plot per partial                        (section 5)
#   plateau/   plateau tables and plots per partial          (section 6)

REPORT_SECTIONS <- c(
  qc      = "1. Sample QC",
  blast   = "2. BLAST hit-count summary",
  peaks   = "3. Fragment-length peaks (KDE)",
  extract = "4. Peak read extraction",
  depth   = "5. Depth of partial species",
  plateau = "6. Plateau changes"
)

html_escape <- function(x) {
  x <- as.character(x)
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x
}

read_tsv_safe <- function(path) {
  if (!file.exists(path) || file.info(path)$size == 0) {
    return(NULL)
  }

  tryCatch(
    read.table(
      path,
      sep = "\t",
      header = TRUE,
      check.names = FALSE,
      stringsAsFactors = FALSE,
      quote = "",
      comment.char = ""
    ),
    error = function(e) NULL
  )
}

fmt_num <- function(x, digits = 1) {
  x <- suppressWarnings(as.numeric(x))
  out <- ifelse(
    is.finite(x),
    format(round(x, digits), big.mark = ",", nsmall = 0, scientific = FALSE, trim = TRUE),
    "NA"
  )
  as.character(out)
}
# -------------------------
# Names of partial species
#   <sample_id>.hits_<h>.center_<c>.chunks.depth.txt
# -------------------------
parse_partial <- function(x) {
  x <- basename(x)

  hit <- sub(".*\\.(hits_[0-9]+)\\..*", "\\1", x)
  hit[!grepl("\\.hits_[0-9]+\\.", x)] <- NA_character_

  center <- suppressWarnings(as.numeric(sub(".*\\.center_([0-9]+)\\..*", "\\1", x)))
  center[!grepl("\\.center_[0-9]+\\.", x)] <- NA_real_

  data.frame(hit_group = hit, peak_center = center, stringsAsFactors = FALSE)
}

order_partials <- function(x) {
  p <- parse_partial(x)
  hit_n <- suppressWarnings(as.numeric(sub("hits_", "", p$hit_group)))
  order(hit_n, p$peak_center, x, na.last = TRUE)
}

partial_label <- function(x) {
  p <- parse_partial(x)
  ifelse(
    is.na(p$hit_group) | is.na(p$peak_center),
    basename(x),
    paste0(p$hit_group, ", peak center ", format(p$peak_center, scientific = FALSE), " bp")
  )
}

qc_caption <- function(x) {
  ifelse(
    grepl("qc[.]01_", x), "Read-length distribution of all reads",
    ifelse(
      grepl("qc[.]02_", x), "Read-length distribution excluding the full-length AAV (AAV length +/- 200 bp)",
      ifelse(grepl("qc[.]03_", x), "Depth across the full AAV reference", x)
    )
  )
}

kde_caption <- function(x) {
  hit <- sub(".*\\.(hits_[0-9]+)\\..*", "\\1", x)
  ifelse(grepl("\\.hits_[0-9]+\\.", x), paste0("Fragment-length distribution, ", hit), x)
}

# -------------------------
# Depth plot of every partial (base R, one PNG per depth file)
# -------------------------
make_depth_plots <- function(outdir) {
  depth_files <- list.files(file.path(outdir, "depth"), pattern = "[.]depth[.]txt$", full.names = TRUE)
  plot_dir <- file.path(outdir, "plots")
  dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

  for (f in depth_files) {
    d <- tryCatch(read.table(f, sep = "\t", header = FALSE), error = function(e) NULL)

    if (is.null(d) || nrow(d) == 0 || ncol(d) < 3) {
      next
    }

    colnames(d)[1:3] <- c("CHR", "POS", "DEPTH")

    means <- sort(tapply(d$DEPTH, d$CHR, mean), decreasing = TRUE)
    contigs <- names(means)[seq_len(min(6, length(means)))]

    png(
      file.path(plot_dir, paste0(basename(f), ".png")),
      width = 1600, height = 520 * length(contigs), res = 150
    )

    par(mfrow = c(length(contigs), 1), mar = c(4.2, 4.5, 3, 1), las = 1)

    for (ctg in contigs) {
      sub <- d[d$CHR == ctg, ]
      y_max <- max(sub$DEPTH, na.rm = TRUE)

      if (!is.finite(y_max) || y_max <= 0) {
        y_max <- 1
      }

      plot(
        sub$POS,
        sub$DEPTH,
        type = "l",
        col = "#1F3A5F",
        main = paste0(partial_label(f), " [", ctg, "]"),
        xlab = "Position (bp)",
        ylab = "Depth",
        ylim = c(0, y_max * 1.05),
        cex.main = 0.95
      )
      grid(col = "gray90", lty = 1)
    }

    dev.off()
  }

  invisible(NULL)
}

# -------------------------
# Load everything the report needs
# -------------------------
load_report_data <- function(sid, outdir) {
  qc_dir <- file.path(outdir, "qc")
  blast_dir <- file.path(outdir, "blast")
  peaks_dir <- file.path(outdir, "peaks")
  plot_dir <- file.path(outdir, "plots")
  plateau_dir <- file.path(outdir, "plateau")

  d <- list(sid = sid, outdir = outdir)

  total_reads_file <- file.path(qc_dir, paste0(sid, ".total_reads.txt"))
  d$total_reads <- NA_character_
  if (file.exists(total_reads_file)) {
    d$total_reads <- trimws(readLines(total_reads_file, warn = FALSE, n = 1))
  }

  d$qc_summary <- read_tsv_safe(file.path(qc_dir, paste0(sid, ".qc_summary.tsv")))
  d$qc_pngs <- sort(list.files(qc_dir, pattern = "[.]png$"))

  d$blast <- read_tsv_safe(file.path(blast_dir, paste0(sid, ".blast.hit_count_summary.tsv")))

  d$peaks <- read_tsv_safe(file.path(peaks_dir, paste0(sid, ".all_hit_groups.peaks.tsv")))
  kde <- list.files(peaks_dir, pattern = "[.]kde[.]png$")
  d$kde_pngs <- kde[order_partials(kde)]

  d$extract <- read_tsv_safe(file.path(peaks_dir, paste0(sid, ".peak_read_extraction_summary.tsv")))

  depth_pngs <- list.files(plot_dir, pattern = "[.]png$")
  d$depth_pngs <- depth_pngs[order_partials(depth_pngs)]

  d$plateau_by_file <- read_tsv_safe(file.path(plateau_dir, "plateau_changes_by_file.tsv"))
  d$plateau_by_change <- read_tsv_safe(file.path(plateau_dir, "plateau_changes_by_change.tsv"))
  plateau_pngs <- list.files(plateau_dir, pattern = "[.]plateau_changes[.]png$")
  d$plateau_pngs <- plateau_pngs[order_partials(plateau_pngs)]

  d
}

qc_value <- function(d, metric) {
  qs <- d$qc_summary
  if (is.null(qs) || !all(c("metric", "value") %in% colnames(qs))) {
    return("NA")
  }
  v <- qs$value[qs$metric == metric]
  if (length(v) == 0) "NA" else as.character(v[1])
}
# -------------------------
# Display tables (all return plain character data frames)
# -------------------------
table_blast <- function(d) {
  if (is.null(d$blast)) return(NULL)
  out <- d$blast
  colnames(out) <- c("Reads (n)", "BLAST hits per read")[seq_len(ncol(out))]
  out <- out[, rev(seq_len(ncol(out))), drop = FALSE]
  out[] <- lapply(out, fmt_num, digits = 0)
  out
}

table_peaks <- function(d) {
  p <- d$peaks
  if (is.null(p) || nrow(p) == 0) return(NULL)
  data.frame(
    "Hit group" = p$hit_group,
    "Window start (bp)" = fmt_num(p$bin_start, 0),
    "Window end (bp)" = fmt_num(p$bin_end, 0),
    "Reads" = fmt_num(p$count, 0),
    "% of total reads" = fmt_num(p$percentage, 3),
    "Fragment length (bp)" = fmt_num(p$fragment_length, 1),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

table_extract <- function(d) {
  e <- d$extract
  if (is.null(e) || nrow(e) == 0) return(NULL)
  data.frame(
    "Hit group" = e$hit_group,
    "Peak center (bp)" = fmt_num(e$peak_center, 0),
    "Window start (bp)" = fmt_num(e$win_start, 0),
    "Window end (bp)" = fmt_num(e$win_end, 0),
    "Reads extracted" = fmt_num(e$n_ids, 0),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}
# One row per partial and contig: number of plateaus / changes and positions
table_plateau_overview <- function(d) {
  f <- d$plateau_by_file
  if (is.null(f) || nrow(f) == 0) return(NULL)

  ch <- d$plateau_by_change
  p <- parse_partial(f$file)

  positions <- vapply(seq_len(nrow(f)), function(i) {
    if (is.null(ch) || nrow(ch) == 0) return("none")
    hit <- ch$file == f$file[i] & ch$contig == f$contig[i]
    hit[is.na(hit)] <- FALSE
    if (!any(hit)) return("none")
    paste(fmt_num(sort(ch$x_boundary[hit]), 0), collapse = ", ")
  }, character(1))

  out <- data.frame(
    "Hit group" = p$hit_group,
    "Peak center (bp)" = fmt_num(p$peak_center, 0),
    "Contig" = f$contig,
    "Plateaus" = fmt_num(f$n_plateaus, 0),
    "Changes" = fmt_num(f$n_changes, 0),
    "Change positions (bp)" = positions,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  if ("error" %in% colnames(f)) {
    failed <- !is.na(f$error) & nzchar(f$error)
    out[failed, "Change positions (bp)"] <- paste("analysis failed:", f$error[failed])
  }

  out[order_partials(f$file), , drop = FALSE]
}

table_plateau_changes <- function(d) {
  ch <- d$plateau_by_change
  if (is.null(ch) || nrow(ch) == 0) return(NULL)

  p <- parse_partial(ch$file)

  out <- data.frame(
    "Hit group" = p$hit_group,
    "Peak center (bp)" = fmt_num(p$peak_center, 0),
    "Contig" = ch$contig,
    "Change" = fmt_num(ch$change_number, 0),
    "Position (bp)" = fmt_num(ch$x_boundary, 0),
    "Direction" = ch$direction,
    "Depth before" = fmt_num(ch$left_plateau_median, 1),
    "Depth after" = fmt_num(ch$right_plateau_median, 1),
    "Difference" = fmt_num(ch$plateau_difference, 1),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  out[order_partials(ch$file), , drop = FALSE]
}
# Headline numbers shown at the top of the report
report_kpis <- function(d) {
  n_partials <- NA_integer_
  if (!is.null(d$extract)) {
    n_partials <- sum(suppressWarnings(as.numeric(d$extract$n_ids)) > 0, na.rm = TRUE)
  }

  n_changes <- NA_integer_
  if (!is.null(d$plateau_by_change)) {
    n_changes <- nrow(d$plateau_by_change)
  }

  list(
    "Total reads" = fmt_num(d$total_reads, 0),
    "Median read length (bp)" = qc_value(d, "Median read length (bp)"),
    "Partial species" = fmt_num(n_partials, 0),
    "Plateau changes" = fmt_num(n_changes, 0)
  )
}
