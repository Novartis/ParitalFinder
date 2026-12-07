// modules/scaav_plateau_changes/main.nf
nextflow.enable.dsl=2

/*
 * Module: SCAAV_PLATEAU_CHANGES
 *
 * Detects plateau changes in the depth profile of every detected partial
 * (<sample_id>.hits_<h>.center_<c>.chunks.depth.txt) and marks each change
 * with a vertical line in the depth plot.
 *
 * Input channel (in_ch):
 *   tuple( sample_id, align_depth_dir )
 *
 * Output:
 *   tuple( sample_id, plateau_<sample_id>/ )
 *     <depth file>.<contig>.plateau_changes.pdf / .png
 *     plateau_changes_by_file.tsv      one row per partial and contig
 *     plateau_changes_by_change.tsv    one row per detected plateau change
 *     plateau_segments_by_file.tsv     one row per plateau
 *
 * Optional params (default: automatic):
 *   plateau_window_points, plateau_min_change, plateau_cluster_gap, plateau_max_changes
 */

process PLATEAU_CHANGES_PER_SAMPLE {
  tag "${sample_id}"
  publishDir "${params.outdir}/plateau_changes", mode: 'copy'

  input:
    tuple val(sample_id), path(align_depth_dir)

  output:
    tuple val(sample_id), path("plateau_${sample_id}")

  shell:
  '''
  set -euo pipefail

  PLATEAU_SCRIPT="!{moduleDir}/plateau_changes.R"

  WINDOW_POINTS="!{params.plateau_window_points ?: 'NA'}"
  MIN_CHANGE="!{params.plateau_min_change ?: 'NA'}"
  CLUSTER_GAP="!{params.plateau_cluster_gap ?: 'NA'}"
  MAX_CHANGES="!{params.plateau_max_changes ?: 20}"

  if [ ! -f "$PLATEAU_SCRIPT" ]; then
    echo "ERROR: plateau change R script not found: $PLATEAU_SCRIPT" 1>&2
    exit 1
  fi
  OUTDIR="plateau_!{sample_id}"
  mkdir -p "$OUTDIR"

  Rscript "$PLATEAU_SCRIPT" \
    "!{align_depth_dir}" \
    "$OUTDIR" \
    "$WINDOW_POINTS" \
    "$MIN_CHANGE" \
    "$CLUSTER_GAP" \
    "$MAX_CHANGES"
  '''
}

workflow SCAAV_PLATEAU_CHANGES {
  take:
    in_ch

  main:
    plateau = PLATEAU_CHANGES_PER_SAMPLE(in_ch)

  emit:
    plateau
}
