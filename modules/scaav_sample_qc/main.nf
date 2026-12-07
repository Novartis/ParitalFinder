// modules/scaav_sample_qc/main.nf
nextflow.enable.dsl=2

/*
 * Module: SCAAV_SAMPLE_QC
 *
 * Section 1 of the final report (sample-level QC).
 *
 * Inputs (in_ch):
 *   tuple( sample_id, aav_length, fullAAV_pbmm2_index, hifi_bam )
 *
 * Outputs:
 *   total_reads: tuple( sample_id, <sample_id>.total_reads.txt )
 *   qc:          tuple( sample_id, qc_<sample_id>/ )
 *                  <sample_id>.qc.01_all_read_lengths.png
 *                  <sample_id>.qc.02_filtered_read_lengths.png
 *                  <sample_id>.qc.03_fullAAV_depth.png
 *                  <sample_id>.qc_summary.tsv
 */

/*
 * Count total reads in the original PacBio HiFi BAM for each sample
 */
process COUNT_BAM_READS {
  tag "${sample_id}"
  publishDir "${params.outdir}/bam_read_counts", mode: 'copy'

  input:
    tuple val(sample_id), path(hifi_bam)

  output:
    tuple val(sample_id), path("${sample_id}.total_reads.txt")

  script:
  """
  set -euo pipefail

  samtools view -c "${hifi_bam}" > "${sample_id}.total_reads.txt"
  """
}
/*
 * Read-length histograms and full-AAV depth for each sample
 */
process SAMPLE_QC_PER_SAMPLE {
  tag "${sample_id}"
  publishDir "${params.outdir}/sample_qc", mode: 'copy'

  input:
    tuple val(sample_id), val(aav_length), path(fullAAV_pbmm2_index), path(hifi_bam)

  output:
    tuple val(sample_id), path("qc_${sample_id}")

  cpus { params.pbmm2_threads ?: 8 }

  shell:
  '''
  set -euo pipefail

  SAMPLE_ID="!{sample_id}"
  AAV_LENGTH="!{aav_length}"
  FULLAAV_INDEX="!{fullAAV_pbmm2_index}"
  HIFI_BAM="!{hifi_bam}"

  PRESET="!{params.pbmm2_preset ?: 'CCS'}"
  THREADS="!{params.pbmm2_threads ?: 8}"
  SORT_THREADS="!{params.pbmm2_sort_threads ?: 2}"

  QC_SCRIPT="!{moduleDir}/qc_plots.R"

  if [ ! -f "$QC_SCRIPT" ]; then
    echo "ERROR: QC plot R script not found: $QC_SCRIPT" 1>&2
    exit 1
  fi

  if [ -z "$AAV_LENGTH" ] || ! echo "$AAV_LENGTH" | grep -Eq '^[0-9]+$'; then
    echo "ERROR: aav_length must be an integer for QC plots, got: $AAV_LENGTH" 1>&2
    exit 1
  fi

  OUTDIR="qc_${SAMPLE_ID}"
  mkdir -p "$OUTDIR" tmp
  READ_LENGTHS="tmp/${SAMPLE_ID}.read_lengths.txt"
  READS_FASTA="tmp/${SAMPLE_ID}.reads_for_length.fasta"
  FULLAAV_BAM="tmp/${SAMPLE_ID}.fullAAV.aligned.bam"
  FULLAAV_DEPTH="tmp/${SAMPLE_ID}.fullAAV.depth.txt"

  # Extract read lengths from the original PacBio HiFi BAM.
  samtools fasta -@ "$THREADS" "$HIFI_BAM" > "$READS_FASTA"

  awk '
    BEGIN {
      seq = ""
    }
    /^>/ {
      if (seq != "") {
        print length(seq)
      }
      seq = ""
      next
    }
    {
      gsub(/[[:space:]]/, "", $0)
      seq = seq $0
    }
    END {
      if (seq != "") {
        print length(seq)
      }
    }
  ' "$READS_FASTA" > "$READ_LENGTHS"

  if [ ! -s "$READ_LENGTHS" ]; then
    samtools view "$HIFI_BAM" \
      | awk '$10!="*" && length($10)>0 {print length($10)}' \
      > "$READ_LENGTHS"
  fi
  # Align the original PacBio HiFi BAM to the full AAV pbmm2 index.
  pbmm2 align "$FULLAAV_INDEX" "$HIFI_BAM" "$FULLAAV_BAM" \
    --preset "$PRESET" \
    --sort \
    -j "$THREADS" \
    -J "$SORT_THREADS"

  samtools index "$FULLAAV_BAM"

  # Get depth for all positions in the reference.
  samtools depth -aa "$FULLAAV_BAM" > "$FULLAAV_DEPTH"

  Rscript "$QC_SCRIPT" \
    "$SAMPLE_ID" \
    "$AAV_LENGTH" \
    "$READ_LENGTHS" \
    "$FULLAAV_DEPTH" \
    "$OUTDIR"
  '''
}

workflow SCAAV_SAMPLE_QC {
  take:
    in_ch

  main:
    total_reads = COUNT_BAM_READS(
      in_ch.map { sid, aavLen, fullAAVIdx, bam -> tuple(sid, bam) }
    )

    qc = SAMPLE_QC_PER_SAMPLE(in_ch)

  emit:
    total_reads
    qc
}
