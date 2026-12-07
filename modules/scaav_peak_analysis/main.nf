// modules/scaav_peak_analysis/main.nf
nextflow.enable.dsl=2

process PEAK_ANALYSIS_PER_SAMPLE {
  tag "${sample_id}"
  publishDir "${params.outdir}/peak_analysis", mode: 'copy'

  input:
    tuple val(sample_id), val(aav_length), val(sample_total_reads), val(min_num_reads), path(groups_dir)

  output:
    tuple val(sample_id), path("peaks_${sample_id}")

  shell:
  '''
  set -euo pipefail

  AAVLEN="!{aav_length}"
  SAMPLE_TOTAL_READS="!{sample_total_reads}"
  MIN_NUM_READS="!{min_num_reads}"

  PEAK_DETECT_SCRIPT="!{moduleDir}/peak_detection.R"

  KDE_MIN_SCALES="!{params.kde_min_scales ?: 2}"
  KDE_GRID_N="!{params.kde_grid_n ?: 512}"
  KDE_PROM_FRAC="!{params.kde_prom_frac ?: 0.01}"
  KDE_MERGE_FRAC="!{params.kde_merge_frac ?: 0.01}"
  REPORT_WIN="!{params.kde_report_window ?: 50}"
  if [ ! -f "$PEAK_DETECT_SCRIPT" ]; then
    echo "ERROR: standalone peak detection R script not found: $PEAK_DETECT_SCRIPT" 1>&2
    exit 1
  fi

  if [ -z "$AAVLEN" ] || ! echo "$AAVLEN" | grep -Eq '^[0-9]+$'; then
    echo "ERROR: aav_length must be an integer, got: $AAVLEN" 1>&2
    exit 1
  fi

  if [ -z "$SAMPLE_TOTAL_READS" ] || ! echo "$SAMPLE_TOTAL_READS" | grep -Eq '^[0-9]+$'; then
    echo "ERROR: sample_total_reads must be an integer, got: $SAMPLE_TOTAL_READS" 1>&2
    exit 1
  fi

  if [ -z "$MIN_NUM_READS" ] || ! echo "$MIN_NUM_READS" | grep -Eq '^[0-9]+$'; then
    echo "ERROR: min_num_reads must be a non-negative integer, got: $MIN_NUM_READS" 1>&2
    exit 1
  fi

  if ! echo "$KDE_MIN_SCALES" | grep -Eq '^[0-9]+$' || [ "$KDE_MIN_SCALES" -le 0 ]; then
    echo "ERROR: kde_min_scales must be a positive integer, got: $KDE_MIN_SCALES" 1>&2
    exit 1
  fi

  if ! echo "$KDE_GRID_N" | grep -Eq '^[0-9]+$' || [ "$KDE_GRID_N" -lt 32 ]; then
    echo "ERROR: kde_grid_n must be an integer >= 32, got: $KDE_GRID_N" 1>&2
    exit 1
  fi

  if ! echo "$KDE_PROM_FRAC" | grep -Eq '^[0-9]*([.][0-9]+)?$|^[0-9]+([.][0-9]*)?$'; then
    echo "ERROR: kde_prom_frac must be numeric, got: $KDE_PROM_FRAC" 1>&2
    exit 1
  fi

  if ! echo "$KDE_MERGE_FRAC" | grep -Eq '^[0-9]*([.][0-9]+)?$|^[0-9]+([.][0-9]*)?$'; then
    echo "ERROR: kde_merge_frac must be numeric, got: $KDE_MERGE_FRAC" 1>&2
    exit 1
  fi

  if ! echo "$REPORT_WIN" | grep -Eq '^[0-9]+$' || [ "$REPORT_WIN" -lt 0 ]; then
    echo "ERROR: kde_report_window must be a non-negative integer, got: $REPORT_WIN" 1>&2
    exit 1
  fi

  EXCL_MIN=$((AAVLEN - 50))
  EXCL_MAX=$((AAVLEN + 50))

  if [ "$EXCL_MIN" -lt 0 ]; then
    EXCL_MIN=0
  fi
  outdir="peaks_!{sample_id}"
  mkdir -p "$outdir" tmp

  summary="$outdir/!{sample_id}.all_hit_groups.peaks.tsv"
  summary_tmp="tmp/!{sample_id}.all_hit_groups.peaks.unsorted.tsv"

  printf "sample_id\thit_group\tbin_start\tbin_end\tcount\tpercentage\tfragment_length\n" > "$summary"
  : > "$summary_tmp"

  filt_report="$outdir/!{sample_id}.length_filter_report.tsv"
  printf "sample_id\thit_group\taav_length\tsample_total_reads\tmin_num_reads\texcluded_range_start\texcluded_range_end\tgroup_total_seqs\tkept_seqs\texcluded_seqs\n" > "$filt_report"

  shopt -s nullglob
  lenfiles=( "!{groups_dir}"/*.seq_id_length.txt )

  if [ ${#lenfiles[@]} -eq 0 ]; then
    echo "WARNING: No *.seq_id_length.txt files found under !{groups_dir} for !{sample_id}" 1>&2
    exit 0
  fi

  for lenfile in "${lenfiles[@]}"; do
    bn=$(basename "$lenfile")
    prefix="${bn%.seq_id_length.txt}"

    hit_group=$(echo "$prefix" | awk -v S="!{sample_id}." 'index($0,S)==1{print substr($0,length(S)+1); next} {print "unknown"}')

    lengths_txt="$outdir/${prefix}.lengths.txt"
    kde_tsv="$outdir/${prefix}.kde.peaks.tsv"
    kde_png="$outdir/${prefix}.kde.png"
    peak_metrics="$outdir/${prefix}.peak_metrics.tsv"
    peaks="$outdir/${prefix}.peaks.tsv"

    group_total_seqs=$(awk 'NF>=2{l=$2+0; if(l>=0) n++} END{print n+0}' "$lenfile")

    excluded_seqs=$(awk -v L="$EXCL_MIN" -v U="$EXCL_MAX" '
      NF>=2{
        l=$2+0
        if(l>=0 && l>=L && l<=U) x++
      }
      END{print x+0}
    ' "$lenfile")

    kept_seqs=$((group_total_seqs - excluded_seqs))

    if [ "$kept_seqs" -lt 0 ]; then
      kept_seqs=0
    fi
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
      "!{sample_id}" \
      "$hit_group" \
      "$AAVLEN" \
      "$SAMPLE_TOTAL_READS" \
      "$MIN_NUM_READS" \
      "$EXCL_MIN" \
      "$EXCL_MAX" \
      "$group_total_seqs" \
      "$kept_seqs" \
      "$excluded_seqs" >> "$filt_report"

    # Peak detection input:
    # This is the filtered read-length file.
    # Lengths within AAV length +/- 50 bp are removed before KDE.
    awk -v L="$EXCL_MIN" -v U="$EXCL_MAX" '
      NF>=2{
        len=$2+0
        if(len<0) next
        if(len>=L && len<=U) next
        print len
      }
    ' "$lenfile" > "$lengths_txt"

    n_lengths=$(awk 'NF>0{n++} END{print n+0}' "$lengths_txt")

    if [ "$n_lengths" -lt 2 ]; then
      printf "peak_id\tpeak_position\tpeak_density\tbase_bandwidth\n" > "$kde_tsv"
      printf "peak_id\tpeak_position\tbin_start\tbin_end\tcount\tpercentage\n" > "$peak_metrics"
      : > "$peaks"

      Rscript "$PEAK_DETECT_SCRIPT" \
        "$lengths_txt" \
        "$kde_tsv" \
        "$kde_png" \
        "$KDE_MIN_SCALES" \
        "$KDE_GRID_N" \
        "$KDE_PROM_FRAC" \
        "$KDE_MERGE_FRAC" || true

      continue
    fi
    # Standalone R script performs KDE peak detection.
    # Important:
    #   - Input is filtered read lengths: $lengths_txt
    #   - Output is raw KDE peaks: $kde_tsv
    Rscript "$PEAK_DETECT_SCRIPT" \
      "$lengths_txt" \
      "$kde_tsv" \
      "$kde_png" \
      "$KDE_MIN_SCALES" \
      "$KDE_GRID_N" \
      "$KDE_PROM_FRAC" \
      "$KDE_MERGE_FRAC"

    if [ ! -f "$kde_tsv" ]; then
      echo "ERROR: peak detection script did not create expected TSV: $kde_tsv" 1>&2
      exit 1
    fi

    if [ "$(awk 'END{print NR+0}' "$kde_tsv")" -le 1 ]; then
      printf "peak_id\tpeak_position\tbin_start\tbin_end\tcount\tpercentage\n" > "$peak_metrics"
      : > "$peaks"
      continue
    fi

    # Convert KDE peak positions to counting windows.
    awk -v WIN="$REPORT_WIN" 'BEGIN{OFS="\t"}
      NR==1 {next}
      NF>=2{
        pid=$1
        p=$2+0
        c=int(p+0.5)
        s=c-WIN
        e=c+WIN
        if(s<0) s=0
        print pid, p, s, e
      }
    ' "$kde_tsv" > "tmp/${prefix}.kde.peaks.windows.tsv"

    printf "peak_id\tpeak_position\tbin_start\tbin_end\tcount\tpercentage\n" > "$peak_metrics"

        # Read count setup:
    #   - KDE peak detection uses filtered lengths_txt
    #   - Read counting remains the current behavior:
    #       counts are calculated from the original unfiltered seq_id_length file.
    awk -v TOTAL="$SAMPLE_TOTAL_READS" '
      BEGIN{OFS="\t"}
      NR==FNR {
        pid[NR]=$1
        pos[NR]=$2
        start[NR]=$3
        end[NR]=$4
        n=NR
        next
      }
      NF>=2{
        len=$2+0
        if(len<0) next

        for(i=1;i<=n;i++){
          if(len>=start[i] && len<=end[i]) cnt[i]++
        }
      }
      END{
        for(i=1;i<=n;i++){
          c=(cnt[i]+0)
          pct=(TOTAL>0 ? (100.0*c/TOTAL) : 0)
          print pid[i], sprintf("%.10f", pos[i]), start[i], end[i], c, sprintf("%.10f", pct)
        }
      }
    ' "tmp/${prefix}.kde.peaks.windows.tsv" "$lenfile" \
      | sort -t "$(printf '\t')" -k5,5nr -k3,3n >> "$peak_metrics"

    # Per-hit-group peak file.
    # Current behavior retained:
    #   report if count > MIN_NUM_READS.
    awk -F'\t' -v MINN="$MIN_NUM_READS" 'BEGIN{OFS="\t"}
      NR==1 {next}
      ($5+0) > MINN {print $3, $4, $5}
    ' "$peak_metrics" > "$peaks"

    # Per-sample summary across all hit groups.
    awk -F'\t' -v SID="!{sample_id}" -v HG="$hit_group" -v MINN="$MIN_NUM_READS" 'BEGIN{OFS="\t"}
      NR==1 {next}
      ($5+0) > MINN {
        frag=($3+$4)/2.0
        print SID, HG, $3, $4, $5, $6, sprintf("%.1f", frag)
      }
    ' "$peak_metrics" >> "$summary_tmp"
    # Re-create the KDE PNG so that only reported peaks are plotted.
    # The raw KDE peak file remains available as:
    #   ${prefix}.kde.peaks.tsv
    Rscript - "$lengths_txt" "$kde_tsv" "$peak_metrics" "$kde_png" "$MIN_NUM_READS" <<'RSCRIPT'
args <- commandArgs(trailingOnly = TRUE)

lengths_file <- args[1]
kde_file <- args[2]
metrics_file <- args[3]
output_png <- args[4]
min_reads <- as.numeric(args[5])

x <- tryCatch(
  scan(lengths_file, what = numeric(), quiet = TRUE),
  error = function(e) numeric(0)
)

x <- x[is.finite(x)]

png(filename = output_png, width = 1000, height = 700)

if (length(x) < 2) {
  plot.new()
  title(main = "Histogram with KDE and Reported Peaks")
  text(0.5, 0.5, "Need at least 2 finite samples", cex = 1.2)
  dev.off()
  quit(status = 0)
}

kde_df <- tryCatch(
  read.table(kde_file, sep = "\t", header = TRUE, check.names = FALSE),
  error = function(e) data.frame()
)

metrics <- tryCatch(
  read.table(metrics_file, sep = "\t", header = TRUE, check.names = FALSE),
  error = function(e) data.frame()
)

bw <- NA_real_

if (nrow(kde_df) > 0 && "base_bandwidth" %in% colnames(kde_df)) {
  bw <- suppressWarnings(as.numeric(kde_df$base_bandwidth[1]))
}

if (is.finite(bw) && bw > 0) {
  d <- density(x, bw = bw)
} else {
  d <- density(x)
  bw <- d$bw
}

reported <- data.frame()
if (
  nrow(metrics) > 0 &&
  all(c("peak_position", "count") %in% colnames(metrics))
) {
  reported <- metrics[metrics$count > min_reads, , drop = FALSE]
}

peak_y <- numeric(0)

if (nrow(reported) > 0) {
  peak_y <- approx(
    d$x,
    d$y,
    xout = reported$peak_position,
    rule = 2
  )$y
}

hist_info <- hist(x, breaks = "FD", plot = FALSE, probability = TRUE)

y_max <- max(
  hist_info$density,
  d$y,
  if (length(peak_y) > 0) peak_y else 0,
  na.rm = TRUE
)

hist(
  x,
  breaks = "FD",
  probability = TRUE,
  col = "gray85",
  border = "white",
  xlab = "Fragment length",
  ylab = "Density",
  main = sprintf(
    "Histogram with KDE and Reported Peaks, read cutoff > %s",
    min_reads
  ),
  ylim = c(0, y_max * 1.15)
)

lines(d$x, d$y, col = "navy", lwd = 2)
rug(x, col = "gray40")
if (nrow(reported) > 0) {
  abline(v = reported$peak_position, col = "red", lty = 2, lwd = 2)
  points(reported$peak_position, peak_y, pch = 19, col = "red", cex = 1.2)

  labels <- paste0(
    sprintf("%.1f", reported$peak_position),
    "\nreads=",
    reported$count
  )

  text(
    reported$peak_position,
    peak_y,
    labels = labels,
    pos = 3,
    col = "red",
    cex = 0.85
  )

  legend(
    "topright",
    legend = c(
      "Histogram",
      sprintf("KDE bw = %.4f", bw),
      "Reported peaks"
    ),
    fill = c("gray85", NA, NA),
    border = c("white", NA, NA),
    col = c(NA, "navy", "red"),
    lty = c(NA, 1, 2),
    lwd = c(NA, 2, 2),
    pch = c(NA, NA, 19),
    bty = "n"
  )
} else {
  legend(
    "topright",
    legend = c(
      "Histogram",
      sprintf("KDE bw = %.4f", bw),
      "No peaks above read cutoff"
    ),
    fill = c("gray85", NA, NA),
    border = c("white", NA, NA),
    col = c(NA, "navy", NA),
    lty = c(NA, 1, NA),
    lwd = c(NA, 2, NA),
    bty = "n"
  )
}

dev.off()
RSCRIPT

  done

  if [ -s "$summary_tmp" ]; then
    sort -t "$(printf '\t')" -k5,5nr -k1,1 -k2,2 -k3,3n "$summary_tmp" >> "$summary"
  fi
  '''
}

workflow SCAAV_PEAK_ANALYSIS {
  take:
    in_ch

  main:
    peaks = PEAK_ANALYSIS_PER_SAMPLE(in_ch)

  emit:
    peaks
}
