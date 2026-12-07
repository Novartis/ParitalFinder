// modules/scaav_merge_close_peaks/main.nf
nextflow.enable.dsl=2

/*
 * Module: SCAAV_MERGE_CLOSE_PEAKS
 *
 * Input channel (in_ch):
 *   tuple( sample_id, peaks_dir )
 *
 * Output:
 *   tuple( sample_id, peaks_merged_<sample_id>/ )
 *
 * Rule (per hit group only):
 *   If two adjacent peaks are close (next.bin_start - curr.bin_start < 100),
 *   replace with merged peak:
 *     start = average(curr_start, next_start)
 *     end   = average(curr_end, next_end)
 *     count = curr_count + next_count
 *
 * IMPORTANT FIX:
 *   Only merge per-hit-group peak files: <sample_id>.hits_*.peaks.tsv
 *   Do NOT merge <sample_id>.all_hit_groups.peaks.tsv
 */

process MERGE_CLOSE_PEAKS_PER_SAMPLE {
  tag "${sample_id}"
  publishDir "${params.outdir}/peak_merge", mode: 'copy'

  input:
    tuple val(sample_id), path(peaks_dir)

  output:
    tuple val(sample_id), path("peaks_merged_${sample_id}")

  shell:
  '''
  set -euo pipefail

  INDIR="!{peaks_dir}"
  OUTDIR="peaks_merged_!{sample_id}"
  mkdir -p "$OUTDIR" tmp

  # Copy through useful per-sample reports (optional)
  if [ -f "$INDIR/!{sample_id}.length_filter_report.tsv" ]; then
    cp "$INDIR/!{sample_id}.length_filter_report.tsv" "$OUTDIR/"
  fi
  if [ -f "$INDIR/!{sample_id}.all_hit_groups.peaks.tsv" ]; then
    cp "$INDIR/!{sample_id}.all_hit_groups.peaks.tsv" "$OUTDIR/"
  fi

  # merged summary across hit groups (merged peaks only)
  merged_summary="$OUTDIR/!{sample_id}.all_hit_groups.peaks.merged.tsv"
  printf "sample_id\thit_group\tbin_start\tbin_end\tcount\n" > "$merged_summary"

  shopt -s nullglob
  # FIX: only pick hit-group peak files, not all_hit_groups.peaks.tsv
  peakfiles=( "$INDIR/!{sample_id}.hits_"*.peaks.tsv )

  # If no hit-group peak files exist, still succeed
  if [ ${#peakfiles[@]} -eq 0 ]; then
    exit 0
  fi

  for pf in "${peakfiles[@]}"; do
    bn=$(basename "$pf")

    # extra safety: skip any accidental all_hit_groups file
    if echo "$bn" | grep -q "all_hit_groups.peaks.tsv"; then
      continue
    fi

    prefix="${bn%.peaks.tsv}"   # e.g. sample.hits_2
    hit_group=$(echo "$prefix" | awk -v S="!{sample_id}." 'index($0,S)==1{print substr($0,length(S)+1); next} {print "unknown"}')

    out="$OUTDIR/${prefix}.peaks.merged.tsv"

    # Ensure sorted by bin_start ascending before merging
    # Merge iteratively when adjacent peaks are within 100 bp of bin_start
    sort -n -k1,1 "$pf" | awk 'BEGIN{OFS="\t"; thr=100}
      function round(x){ return int(x+0.5) }
      NR==1{
        cs=$1; ce=$2; cc=$3; next
      }
      {
        ns=$1; ne=$2; nc=$3
        if( (ns - cs) < thr ){
          cs = round((cs + ns)/2)
          ce = round((ce + ne)/2)
          cc = cc + nc
        } else {
          print cs, ce, cc
          cs=ns; ce=ne; cc=nc
        }
      }
      END{
        if(NR>=1) print cs, ce, cc
      }' > "$out"

    # Append merged peaks to per-sample merged summary
    if [ -s "$out" ]; then
      awk -v SID="!{sample_id}" -v HG="$hit_group" 'BEGIN{OFS="\t"}{print SID,HG,$1,$2,$3}' "$out" >> "$merged_summary"
    fi
  done
  '''
}
workflow SCAAV_MERGE_CLOSE_PEAKS {
  take:
    in_ch

  main:
    merged = MERGE_CLOSE_PEAKS_PER_SAMPLE(in_ch)

  emit:
    merged
}
