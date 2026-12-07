#!/usr/bin/env Rscript

# Per-sample PDF report (report_<sample_id>.pdf)
#
# Usage:
#   Rscript report_pdf.R sample_id report_dir
#
# Sections follow the order of the workflow:
#   1 Sample QC, 2 BLAST, 3 KDE peaks, 4 Peak read extraction,
#   5 Depth plots, 6 Plateau changes

args <- commandArgs(trailingOnly = TRUE)
sid <- args[1]
outdir <- args[2]

script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(script_dir, "report_common.R"))

library(grid)

d <- load_report_data(sid, outdir)

navy <- "#1F3A5F"
blue <- "#4C78A8"
grey <- "#6b7785"

pdf(file.path(outdir, paste0("report_", sid, ".pdf")), width = 11, height = 8.5)

page_state <- new.env()
page_state$n <- 0

# New page with a section banner, optional note and a footer
new_page <- function(key, note = NULL, detail = NULL) {
  grid.newpage()
  page_state$n <- page_state$n + 1

  grid.rect(
    x = 0, y = 1, width = 1, height = unit(0.6, "in"),
    just = c("left", "top"), gp = gpar(fill = navy, col = NA)
  )
  grid.text(
    REPORT_SECTIONS[[key]],
    x = unit(0.4, "in"), y = unit(1, "npc") - unit(0.3, "in"),
    just = "left", gp = gpar(fontsize = 18, fontface = "bold", col = "white")
  )

  if (!is.null(detail)) {
    grid.text(
      detail,
      x = unit(1, "npc") - unit(0.4, "in"), y = unit(1, "npc") - unit(0.3, "in"),
      just = "right", gp = gpar(fontsize = 12, col = "white")
    )
  }
  if (!is.null(note)) {
    grid.text(
      note,
      x = unit(0.4, "in"), y = unit(1, "npc") - unit(0.85, "in"),
      just = "left", gp = gpar(fontsize = 10, col = grey)
    )
  }

  grid.lines(
    x = unit.c(unit(0.4, "in"), unit(1, "npc") - unit(0.4, "in")),
    y = unit(0.45, "in"), gp = gpar(col = "gray80")
  )
  grid.text(
    paste("Sample:", sid),
    x = unit(0.4, "in"), y = unit(0.27, "in"),
    just = "left", gp = gpar(fontsize = 9, col = grey)
  )
  grid.text(
    paste("Page", page_state$n),
    x = unit(1, "npc") - unit(0.4, "in"), y = unit(0.27, "in"),
    just = "right", gp = gpar(fontsize = 9, col = grey)
  )
}

empty_page <- function(key, msg, note = NULL) {
  new_page(key, note)
  grid.text(msg, y = 0.5, gp = gpar(fontsize = 14, col = grey, fontface = "italic"))
}

table_theme <- gridExtra::ttheme_default(
  base_size = 10,
  core = list(
    bg_params = list(fill = c("white", "#f2f5f9"), col = NA),
    fg_params = list(hjust = 0, x = 0.05)
  ),
  colhead = list(
    bg_params = list(fill = navy, col = NA),
    fg_params = list(col = "white", fontface = "bold", hjust = 0, x = 0.05)
  )
)
# Paginated table; returns after drawing all pages
table_pages <- function(key, df, title = NULL, note = NULL, rows_per_page = 18, empty_msg = "No data available.") {
  if (is.null(df) || nrow(df) == 0) {
    empty_page(key, empty_msg, note)
    return(invisible(NULL))
  }

  starts <- seq(1, nrow(df), by = rows_per_page)

  for (i in seq_along(starts)) {
    chunk <- df[starts[i]:min(nrow(df), starts[i] + rows_per_page - 1), , drop = FALSE]

    detail <- title
    if (length(starts) > 1) {
      detail <- paste0(if (is.null(title)) "" else paste0(title, "  "), "(", i, "/", length(starts), ")")
    }

    new_page(key, note, detail)

    tg <- gridExtra::tableGrob(chunk, rows = NULL, theme = table_theme)

    pushViewport(viewport(
      y = unit(1, "npc") - unit(1.15, "in"), just = "top",
      width = grobWidth(tg), height = grobHeight(tg)
    ))
    grid.draw(tg)
    popViewport()
  }
}
# Image scaled to fit the page with its aspect ratio preserved
image_page <- function(key, path, caption, note = NULL) {
  new_page(key, note, caption)

  img <- png::readPNG(path)
  aspect <- dim(img)[1] / dim(img)[2]

  avail_w <- 10.2
  avail_h <- 6.4

  w <- avail_w
  h <- w * aspect
  if (h > avail_h) {
    h <- avail_h
    w <- h / aspect
  }

  grid.raster(
    img,
    x = 0.5, y = unit(0.5, "npc") - unit(0.1, "in"),
    width = unit(w, "in"), height = unit(h, "in")
  )
}

image_pages <- function(key, dir, files, captions, note = NULL, empty_msg = "No plots available.") {
  if (length(files) == 0) {
    empty_page(key, empty_msg, note)
    return(invisible(NULL))
  }

  for (i in seq_along(files)) {
    image_page(key, file.path(outdir, dir, files[i]), captions[i], note)
  }
}
# -------------------------
# Title page
# -------------------------
page_state$n <- 1
grid.newpage()

grid.rect(
  x = 0, y = 1, width = 1, height = 0.38,
  just = c("left", "top"), gp = gpar(fill = navy, col = NA)
)
grid.text(
  "Partial rAAV genome report",
  x = unit(0.6, "in"), y = 0.74, just = "left",
  gp = gpar(fontsize = 30, fontface = "bold", col = "white")
)
grid.text(
  paste("Sample:", sid),
  x = unit(0.6, "in"), y = 0.67, just = "left",
  gp = gpar(fontsize = 16, col = "white")
)

kpis <- report_kpis(d)
n_kpi <- length(kpis)
tile_w <- (10 - 0.3 * (n_kpi - 1)) / n_kpi

for (i in seq_len(n_kpi)) {
  x0 <- 0.5 + (i - 1) * (tile_w + 0.3)

  grid.roundrect(
    x = unit(x0, "in"), y = unit(0.5, "npc") + unit(0.35, "in"),
    width = unit(tile_w, "in"), height = unit(1.1, "in"),
    just = c("left", "center"),
    gp = gpar(fill = "#f5f7fa", col = "gray80")
  )
  grid.text(
    kpis[[i]],
    x = unit(x0 + tile_w / 2, "in"), y = unit(0.5, "npc") + unit(0.5, "in"),
    gp = gpar(fontsize = 22, fontface = "bold", col = navy)
  )
  grid.text(
    names(kpis)[i],
    x = unit(x0 + tile_w / 2, "in"), y = unit(0.5, "npc") + unit(0.15, "in"),
    gp = gpar(fontsize = 10, col = grey)
  )
}
grid.text(
  "Contents", x = unit(0.6, "in"), y = unit(0.5, "npc") - unit(0.5, "in"),
  just = "left", gp = gpar(fontsize = 14, fontface = "bold", col = navy)
)
for (i in seq_along(REPORT_SECTIONS)) {
  grid.text(
    REPORT_SECTIONS[[i]],
    x = unit(0.8, "in"), y = unit(0.5, "npc") - unit(0.5, "in") - unit(0.3 * i, "in"),
    just = "left", gp = gpar(fontsize = 12)
  )
}

grid.text(
  paste("Generated", format(Sys.time(), "%Y-%m-%d %H:%M")),
  x = unit(0.6, "in"), y = unit(0.4, "in"), just = "left",
  gp = gpar(fontsize = 9, col = grey)
)
# -------------------------
# 1. Sample QC
# -------------------------
qc_note <- "Read statistics from the original HiFi BAM and the alignment to the full AAV reference."

qc_table <- NULL
if (!is.null(d$qc_summary)) {
  qc_table <- setNames(d$qc_summary, c("Metric", "Value"))
}

table_pages("qc", qc_table, note = qc_note, empty_msg = "No QC summary found.")
image_pages("qc", "qc", d$qc_pngs, qc_caption(d$qc_pngs), note = qc_note, empty_msg = "No QC plots found.")

# -------------------------
# 2. BLAST hit-count summary
# -------------------------
table_pages(
  "blast", table_blast(d),
  note = "Number of reads by number of BLAST hits against the gene of interest.",
  empty_msg = "No BLAST hit count summary found."
)

# -------------------------
# 3. Fragment-length peaks
# -------------------------
peaks_note <- "Only peaks above the read cutoff are reported."

table_pages(
  "peaks", table_peaks(d), title = "Reported peaks", note = peaks_note,
  empty_msg = "No peaks above the read cutoff."
)
image_pages("peaks", "peaks", d$kde_pngs, kde_caption(d$kde_pngs), note = peaks_note, empty_msg = "No KDE plots found.")

# -------------------------
# 4. Peak read extraction
# -------------------------
table_pages(
  "extract", table_extract(d),
  note = "Reads whose length is within 100 bp of each peak center.",
  empty_msg = "No peak read extraction summary found."
)

# -------------------------
# 5. Depth plots
# -------------------------
image_pages(
  "depth", "plots", d$depth_pngs, partial_label(d$depth_pngs),
  note = "Depth of the extracted reads along the AAV reference.",
  empty_msg = "No depth plots found."
)

# -------------------------
# 6. Plateau changes
# -------------------------
plateau_note <- "Red dashed lines mark detected plateau changes."

table_pages(
  "plateau", table_plateau_overview(d), title = "Summary per partial", note = plateau_note,
  empty_msg = "No plateau analysis found."
)

if (!is.null(d$plateau_by_change) && nrow(d$plateau_by_change) > 0) {
  table_pages("plateau", table_plateau_changes(d), title = "Detected changes", note = plateau_note)
} else {
  empty_page("plateau", "No plateau changes detected.", plateau_note)
}

image_pages(
  "plateau", "plateau", d$plateau_pngs, partial_label(d$plateau_pngs),
  note = plateau_note, empty_msg = "No plateau plots found."
)

dev.off()
