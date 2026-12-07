// modules/scaav_final_report/main.nf
nextflow.enable.dsl=2

/*
 * Module: SCAAV_FINAL_REPORT
 *
 * Builds the per-sample HTML and PDF report. Sections follow the order of the
 * workflow:
 *   1. Sample QC                      (scaav_sample_qc)
 *   2. BLAST hit-count summary        (scaav_frag_blast)
 *   3. Fragment-length peaks (KDE)    (scaav_peak_analysis)
 *   4. Peak read extraction           (scaav_extract_peak_reads)
 *   5. Depth of partial species       (scaav_align_chunks_depth)
 *   6. Plateau changes                (scaav_plateau_changes)
 *
 * The report layout lives in report_common.R, report_html.R and report_pdf.R.
 */

process SAMPLE_REPORT {
  tag "${sample_id}"
  publishDir "${params.outdir}/final_report/samples", mode: 'copy'

  input:
    tuple val(sample_id),
          path(total_reads_txt),
          path(qc_dir),
          path(blast_tsv),
          path(peaks_dir),
          path(peak_chunks_dir),
          path(align_depth_dir),
          path(plateau_dir)

  output:
    tuple val(sample_id), path("report_${sample_id}")

  shell:
  '''
  set -euo pipefail

  SAMPLE_ID="!{sample_id}"

  HTML_SCRIPT="!{moduleDir}/report_html.R"
  PDF_SCRIPT="!{moduleDir}/report_pdf.R"

  for s in "$HTML_SCRIPT" "$PDF_SCRIPT" "!{moduleDir}/report_common.R"; do
    if [ ! -f "$s" ]; then
      echo "ERROR: report R script not found: $s" 1>&2
      exit 1
    fi
  done

  OUTDIR="report_${SAMPLE_ID}"
  mkdir -p "$OUTDIR/qc" "$OUTDIR/blast" "$OUTDIR/peaks" "$OUTDIR/depth" "$OUTDIR/plots" "$OUTDIR/plateau"

  # -------------------------
  # 1. Sample QC
  # -------------------------
  cp "!{total_reads_txt}" "$OUTDIR/qc/${SAMPLE_ID}.total_reads.txt"
  cp "!{qc_dir}"/* "$OUTDIR/qc/" 2>/dev/null || true

  # -------------------------
  # 2. BLAST hit-count summary
  # -------------------------
  BLAST_HIT_SUM="$OUTDIR/blast/${SAMPLE_ID}.blast.hit_count_summary.tsv"

  printf "n_queries\thit_count\n" > "$BLAST_HIT_SUM"

  awk -F'\t' '{c[$1]++} END{for (k in c) print c[k]}' "!{blast_tsv}" \
    | sort -n \
    | uniq -c \
    | awk 'BEGIN{OFS="\t"}{print $1,$2}' \
    | sort -k2,2n >> "$BLAST_HIT_SUM"

  # -------------------------
  # 3. Fragment-length peaks and 4. peak read extraction
  # -------------------------
  if [ -f "!{peaks_dir}/${SAMPLE_ID}.all_hit_groups.peaks.tsv" ]; then
    cp "!{peaks_dir}/${SAMPLE_ID}.all_hit_groups.peaks.tsv" "$OUTDIR/peaks/"
  fi

  cp "!{peaks_dir}"/*.kde.png "$OUTDIR/peaks/" 2>/dev/null || true

  if [ -f "!{peak_chunks_dir}/${SAMPLE_ID}.peak_read_extraction_summary.tsv" ]; then
    cp "!{peak_chunks_dir}/${SAMPLE_ID}.peak_read_extraction_summary.tsv" "$OUTDIR/peaks/"
  fi

  # -------------------------
  # 5. Depth of partial species
  # -------------------------
  cp "!{align_depth_dir}"/*.depth.txt "$OUTDIR/depth/" 2>/dev/null || true

  # -------------------------
  # 6. Plateau changes
  # -------------------------
  cp "!{plateau_dir}"/*.png "!{plateau_dir}"/*.tsv "$OUTDIR/plateau/" 2>/dev/null || true

  # -------------------------
  # HTML and PDF report
  # -------------------------
  Rscript "$HTML_SCRIPT" "$SAMPLE_ID" "$OUTDIR"
  Rscript "$PDF_SCRIPT" "$SAMPLE_ID" "$OUTDIR"
  '''
}

workflow SCAAV_FINAL_REPORT {
  take:
    in_ch

  main:
    per_sample = SAMPLE_REPORT(in_ch)

  emit:
    per_sample
}
