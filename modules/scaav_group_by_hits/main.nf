// modules/scaav_group_by_hits/main.nf
nextflow.enable.dsl=2

/*
 * Module: SCAAV_GROUP_BY_HITS (Option 1)
 *
 * Goal:
 *  - Parse merged BLAST output (outfmt 6, qseqid in column 1)
 *  - Count hits per query sequence (qseqid)
 *  - Use list_blast_hit (e.g. "[0,1,2]") to select which hit-count groups to export
 *  - For each allowed hit count h, generate:
 *      groups_<sample_id>/<sample_id>.hits_<h>.fa
 *      groups_<sample_id>/<sample_id>.hits_<h>.seq_id_length.txt
 *    where seq_id_length.txt is created by:
 *      seqtk comp in.fa | awk 'BEGIN{OFS="\t"}{print $1,$2}' > seq_id_length.txt
 *
 * Input channel (in_ch):
 *  tuple( sample_id, list_blast_hit, reads_fasta, merged_blast_tsv )
 *
 * Output channel:
 *  tuple( sample_id, path("groups_<sample_id>") )
 */

process GROUP_FASTA_BY_HITS {
  tag "${sample_id}"
  publishDir "${params.outdir}/grouped_by_hits", mode: 'copy'

  input:
    tuple val(sample_id), val(list_blast_hit), path(reads_fa), path(blast_merged)

  output:
    // Per-sample directory name prevents publishDir collisions across samples
    tuple val(sample_id), path("groups_${sample_id}")

  script:
  """
  set -euo pipefail

  outdir="groups_${sample_id}"
  mkdir -p "\$outdir" tmp

  # 1) Normalize allowed hit counts from list_blast_hit string: "[0, 1,2]" -> "0 1 2"
  cleaned=\$(echo "${list_blast_hit}" | tr -d '[] ')
  if [ -z "\$cleaned" ]; then
    # still produce the per-sample directory
    exit 0
  fi
  echo "\$cleaned" | tr ',' '\\n' | awk 'NF{print \$1}' > tmp/allowed_hits.txt

  # 2) Get all sequence IDs from FASTA (first token after '>')
  awk '/^>/{sub(/^>/,""); split(\$1,a," "); print a[1]}' "${reads_fa}" > tmp/all_ids.txt

  # 3) Count BLAST hits per qseqid (col1). If blast_merged empty, create empty counts.
  if [ -s "${blast_merged}" ]; then
    cut -f1 "${blast_merged}" | sort | uniq -c | awk 'BEGIN{OFS="\\t"}{print \$2,\$1}' > tmp/hitcounts.tsv
  else
    : > tmp/hitcounts.tsv
  fi
  # 4) Full table: every FASTA ID gets a count (default 0)
  # output: id \\t count
  awk -F'\\t' 'NR==FNR{c[\$1]=\$2; next} {print \$1"\\t"( (\$1 in c)?c[\$1]:0 )}' \\
    tmp/hitcounts.tsv tmp/all_ids.txt > tmp/full_counts.tsv

  # 5) For each allowed hit count, subset IDs and generate FASTA + seq_id_length.txt
  while read -r h; do
    [ -z "\$h" ] && continue

    ids="tmp/${sample_id}.ids.hits_\${h}.txt"
    fa="\$outdir/${sample_id}.hits_\${h}.fa"
    len="\$outdir/${sample_id}.hits_\${h}.seq_id_length.txt"

    awk -v HH="\$h" -F'\\t' '\$2==HH{print \$1}' tmp/full_counts.tsv > "\$ids"

    if [ -s "\$ids" ]; then
      seqtk subseq "${reads_fa}" "\$ids" > "\$fa"
    else
      # no sequences for this hit count -> create empty FASTA
      : > "\$fa"
    fi

    # generate length table using the exact command pattern requested
    seqtk comp "\$fa" | awk 'BEGIN{OFS="\\t"}{print \$1,\$2}' > "\$len" || : > "\$len"

  done < tmp/allowed_hits.txt
  """
}

workflow SCAAV_GROUP_BY_HITS {

  take:
    in_ch

  main:
    grouped = GROUP_FASTA_BY_HITS(in_ch)

  emit:
    grouped
}
