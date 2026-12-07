// modules/scaav_extract_peak_reads/main.nf
nextflow.enable.dsl=2

/*
 * Module: SCAAV_EXTRACT_PEAK_READS
 *
 * Inputs (in_ch):
 *   tuple( sample_id, groups_dir, peaks_merged_dir )
 *
 * groups_dir: output from grouped_by_hits module
 *   groups_<sample_id>/
 *     <sample_id>.hits_<h>.fa
 *     <sample_id>.hits_<h>.seq_id_length.txt
 *
 * peaks_merged_dir: output from peak_merge module
 *   peaks_merged_<sample_id>/
 *     <sample_id>.hits_<h>.peaks.merged.tsv   (columns: bin_start bin_end count)
 *
 * Behavior:
 *  - For each hit group peaks file:
 *      for each peak row: compute center = round((bin_start+bin_end)/2)
 *      select ids with length in [center-100, center+100]
 *      seqtk subseq from the hit-group fasta to make fasta per peak
 *
 * Outputs per sample:
 *   tuple(sample_id, peak_reads_<sample_id>/)
 */

process EXTRACT_PEAK_READS_PER_SAMPLE {
  tag "${sample_id}"
  publishDir "${params.outdir}/peak_reads", mode: 'copy'

  input:
    tuple val(sample_id), path(groups_dir), path(peaks_merged_dir)

  output:
    tuple val(sample_id), path("peak_reads_${sample_id}")

  shell:
  '''
  set -euo pipefail

  OUTDIR="peak_reads_!{sample_id}"
  mkdir -p "$OUTDIR" tmp

  # Summary of extraction counts
  summary="$OUTDIR/!{sample_id}.peak_read_extraction_summary.tsv"
  printf "sample_id\thit_group\tpeak_center\twin_start\twin_end\tn_ids\textracted_fasta\n" > "$summary"

  shopt -s nullglob
  peakfiles=( "!{peaks_merged_dir}/!{sample_id}.hits_"*.peaks.merged.tsv )

  # If no peaks files, still succeed
  if [ ${#peakfiles[@]} -eq 0 ]; then
    exit 0
  fi
  for pf in "${peakfiles[@]}"; do
    bn=$(basename "$pf")   # sample.hits_2.peaks.merged.tsv
    prefix="${bn%.peaks.merged.tsv}"   # sample.hits_2
    hit_group=$(echo "$prefix" | awk -v S="!{sample_id}." 'index($0,S)==1{print substr($0,length(S)+1); next} {print "unknown"}')

    # expected group files
    lenfile="!{groups_dir}/${prefix}.seq_id_length.txt"
    fafile="!{groups_dir}/${prefix}.fa"

    # skip if group files missing (keeps pipeline robust)
    if [ ! -f "$lenfile" ] || [ ! -f "$fafile" ]; then
      continue
    fi

    # iterate peaks
    # peaks file columns: bin_start  bin_end  count
    awk 'BEGIN{OFS="\t"} NF>=2{print $1,$2,$3}' "$pf" | while IFS=$'\t' read -r bs be ct; do
      # integer peak center
      center=$(( (bs + be) / 2 ))
      win_start=$(( center - 100 ))
      win_end=$(( center + 100 ))
      if [ "$win_start" -lt 0 ]; then win_start=0; fi

      ids="tmp/${prefix}.center_${center}.ids.txt"
      outfa="$OUTDIR/${prefix}.center_${center}.fa"

      # select IDs whose length falls into [win_start, win_end]
      # seq_id_length.txt columns: id \t length
      awk -v L="$win_start" -v U="$win_end" 'NF>=2{len=$2+0; if(len>=L && len<=U) print $1}' "$lenfile" > "$ids"

      n_ids=$(wc -l < "$ids" | tr -d ' ')
      if [ "$n_ids" -gt 0 ]; then
        seqtk subseq "$fafile" "$ids" > "$outfa"
      else
        : > "$outfa"
      fi

      printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "!{sample_id}" "$hit_group" "$center" "$win_start" "$win_end" "$n_ids" "$(basename "$outfa")" >> "$summary"
    done
  done
  '''
}

workflow SCAAV_EXTRACT_PEAK_READS {
  take:
    in_ch

  main:
    extracted = EXTRACT_PEAK_READS_PER_SAMPLE(in_ch)

  emit:
    extracted
}
