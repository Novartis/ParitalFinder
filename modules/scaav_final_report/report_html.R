#!/usr/bin/env Rscript

# Per-sample HTML report (index.html)
#
# Usage:
#   Rscript report_html.R sample_id report_dir
#
# Sections follow the order of the workflow:
#   1 Sample QC, 2 BLAST, 3 KDE peaks, 4 Peak read extraction,
#   5 Depth plots, 6 Plateau changes

args <- commandArgs(trailingOnly = TRUE)
sid <- args[1]
outdir <- args[2]

script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(script_dir, "report_common.R"))

make_depth_plots(outdir)
d <- load_report_data(sid, outdir)

css <- "
:root { --navy:#1F3A5F; --blue:#4C78A8; --grey:#6b7785; --line:#e3e8ee; --bg:#f5f7fa; }
* { box-sizing:border-box; }
body { margin:0; background:var(--bg); color:#222; font-family:'Segoe UI',Helvetica,Arial,sans-serif; line-height:1.5; }
header { background:linear-gradient(135deg,var(--navy),var(--blue)); color:#fff; padding:28px 40px 22px; }
header h1 { margin:0; font-size:1.7em; font-weight:600; }
header p { margin:4px 0 0; opacity:.85; }
nav { position:sticky; top:0; z-index:5; background:#fff; border-bottom:1px solid var(--line); padding:8px 40px; }
nav a { display:inline-block; margin-right:18px; color:var(--navy); text-decoration:none; font-size:.9em; }
nav a:hover { text-decoration:underline; }
main { max-width:1280px; margin:0 auto; padding:24px 40px 48px; }
.kpis { display:flex; flex-wrap:wrap; gap:16px; margin-bottom:8px; }
.kpi { flex:1 1 200px; background:#fff; border:1px solid var(--line); border-radius:8px; padding:14px 18px; }
.kpi .v { font-size:1.6em; font-weight:600; color:var(--navy); }
.kpi .l { color:var(--grey); font-size:.85em; }
section { background:#fff; border:1px solid var(--line); border-radius:8px; padding:8px 24px 20px; margin-top:24px; }
section h2 { color:var(--navy); border-bottom:2px solid var(--blue); padding-bottom:6px; font-size:1.25em; }
section h3 { color:var(--navy); font-size:1em; margin:22px 0 8px; }
.note { color:var(--grey); font-size:.9em; }
table { border-collapse:collapse; margin:8px 0 16px; font-size:.88em; }
th { background:var(--navy); color:#fff; text-align:left; padding:6px 12px; font-weight:600; }
td { padding:5px 12px; border-bottom:1px solid var(--line); }
tbody tr:nth-child(even) { background:#f7f9fb; }
td.num { text-align:right; font-variant-numeric:tabular-nums; }
figure { margin:12px 0 20px; }
figure img { max-width:100%; border:1px solid var(--line); border-radius:4px; }
figcaption { color:var(--grey); font-size:.85em; margin-top:4px; }
.grid { display:grid; grid-template-columns:repeat(auto-fit,minmax(480px,1fr)); gap:16px; }
.empty { color:var(--grey); font-style:italic; }
footer { text-align:center; color:var(--grey); font-size:.8em; padding:16px; }
@media print { nav { display:none; } section { break-inside:avoid-page; } }
"

is_num_col <- function(x) all(grepl("^-?[0-9][0-9,]*([.][0-9]+)?$|^NA$", x))
table_to_html <- function(df) {
  if (is.null(df) || nrow(df) == 0) {
    return("<p class='empty'>No data available.</p>")
  }

  headers <- paste(sprintf("<th>%s</th>", html_escape(colnames(df))), collapse = "")
  num_cols <- vapply(df, is_num_col, logical(1))

  rows <- vapply(seq_len(nrow(df)), function(i) {
    cells <- vapply(seq_len(ncol(df)), function(j) {
      sprintf("<td%s>%s</td>", if (num_cols[j]) " class='num'" else "", html_escape(df[i, j]))
    }, character(1))
    paste0("<tr>", paste(cells, collapse = ""), "</tr>")
  }, character(1))

  paste0(
    "<table><thead><tr>", headers, "</tr></thead>",
    "<tbody>", paste(rows, collapse = ""), "</tbody></table>"
  )
}

figure_html <- function(src, caption) {
  sprintf(
    "<figure><img src='%s' alt='%s'/><figcaption>%s</figcaption></figure>",
    html_escape(src), html_escape(caption), html_escape(caption)
  )
}

figures_html <- function(subdir, files, captions, grid = FALSE) {
  if (length(files) == 0) {
    return("<p class='empty'>No plots available.</p>")
  }
  figs <- mapply(function(f, cap) figure_html(file.path(subdir, f), cap), files, captions)
  figs <- unname(figs)
  if (grid) c("<div class='grid'>", figs, "</div>") else figs
}

section_open <- function(key, note = NULL) {
  out <- c(
    sprintf("<section id='%s'>", key),
    sprintf("<h2>%s</h2>", html_escape(REPORT_SECTIONS[[key]]))
  )
  if (!is.null(note)) out <- c(out, sprintf("<p class='note'>%s</p>", html_escape(note)))
  out
}

kpis <- report_kpis(d)
html <- c(
  "<!DOCTYPE html>",
  "<html lang='en'><head><meta charset='utf-8'/>",
  sprintf("<title>Partial AAV report: %s</title>", html_escape(sid)),
  "<meta name='viewport' content='width=device-width, initial-scale=1'/>",
  sprintf("<style>%s</style></head><body>", css),
  "<header>",
  "<h1>Partial rAAV genome report</h1>",
  sprintf("<p>Sample: <b>%s</b></p>", html_escape(sid)),
  "</header>",
  "<nav>",
  sprintf("<a href='#%s'>%s</a>", names(REPORT_SECTIONS), html_escape(REPORT_SECTIONS)),
  "</nav>",
  "<main>",
  "<div class='kpis'>",
  sprintf(
    "<div class='kpi'><div class='v'>%s</div><div class='l'>%s</div></div>",
    html_escape(unlist(kpis)), html_escape(names(kpis))
  ),
  "</div>"
)

# 1. Sample QC
html <- c(
  html,
  section_open("qc", "Read statistics from the original HiFi BAM and the alignment to the full AAV reference."),
  if (!is.null(d$qc_summary)) {
    table_to_html(setNames(d$qc_summary, c("Metric", "Value")))
  },
  figures_html("qc", d$qc_pngs, qc_caption(d$qc_pngs)),
  "</section>"
)

# 2. BLAST hit-count summary
html <- c(
  html,
  section_open("blast", "Number of reads by number of BLAST hits against the gene of interest."),
  table_to_html(table_blast(d)),
  "</section>"
)

# 3. KDE peaks
html <- c(
  html,
  section_open("peaks", "Peaks of the read-length distribution per hit group; only peaks above the read cutoff are reported."),
  "<h3>Reported peaks</h3>",
  table_to_html(table_peaks(d)),
  "<h3>Histogram and KDE per hit group</h3>",
  figures_html("peaks", d$kde_pngs, kde_caption(d$kde_pngs), grid = TRUE),
  "</section>"
)
# 4. Peak read extraction
html <- c(
  html,
  section_open("extract", "Reads whose length is within 100 bp of each peak center; these are aligned to the full AAV reference."),
  table_to_html(table_extract(d)),
  "</section>"
)

# 5. Depth plots
html <- c(
  html,
  section_open("depth", "Depth of the extracted reads along the AAV reference, one plot per detected partial."),
  figures_html("plots", d$depth_pngs, partial_label(d$depth_pngs)),
  "</section>"
)

# 6. Plateau changes
html <- c(
  html,
  section_open(
    "plateau",
    "Automatic detection of plateau changes in each depth profile; red dashed lines mark the position of a change."
  ),
  "<h3>Summary per partial</h3>",
  table_to_html(table_plateau_overview(d)),
  "<h3>Detected plateau changes</h3>",
  if (!is.null(d$plateau_by_change) && nrow(d$plateau_by_change) > 0) {
    table_to_html(table_plateau_changes(d))
  } else {
    "<p class='empty'>No plateau changes detected.</p>"
  },
  "<h3>Depth plots with plateau changes</h3>",
  figures_html("plateau", d$plateau_pngs, partial_label(d$plateau_pngs)),
  "</section>",
  "</main>",
  sprintf("<footer>Generated %s</footer>", format(Sys.time(), "%Y-%m-%d %H:%M")),
  "</body></html>"
)
