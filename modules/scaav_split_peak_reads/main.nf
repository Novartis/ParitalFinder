// modules/scaav_split_peak_reads/main.nf
nextflow.enable.dsl=2

process SPLIT_PEAK_FASTA_PER_SAMPLE {
  tag "${sample_id}"
  publishDir "${params.outdir}/peak_reads_chunks", mode: 'copy'

  input:
    tuple val(sample_id), path(peak_reads_dir)

  output:
    tuple val(sample_id), path("peak_reads_chunks_${sample_id}")

  script:
  """
  set -euo pipefail

  INDIR="${peak_reads_dir}"
  OUTDIR="peak_reads_chunks_${sample_id}"
  mkdir -p "\$OUTDIR" tmp

  manifest="\$OUTDIR/${sample_id}.chunk_manifest.tsv"
  printf "sample_id\tinput_fasta\thit_group\tn_chunks\toutput_fasta\n" > "\$manifest"

  # Copy and sort extraction summary if present
  summary_in="\$INDIR/${sample_id}.peak_read_extraction_summary.tsv"
  summary_out="\$OUTDIR/${sample_id}.peak_read_extraction_summary.tsv"

  if [ -f "\$summary_in" ]; then
    tr -d '\r' < "\$summary_in" \
      | awk -F'\\t' 'BEGIN{OFS="\\t"}
          NR==1 {
            print \$1,\$2,\$3,\$4,\$5,\$6,\$7
            next
          }
          NF>=7 {
            print \$1,\$2,\$3,\$4,\$5,\$6,\$7
          }
        ' > "tmp/${sample_id}.peak_read_extraction_summary.normalized.tsv"

    head -n 1 "tmp/${sample_id}.peak_read_extraction_summary.normalized.tsv" > "\$summary_out"

    tail -n +2 "tmp/${sample_id}.peak_read_extraction_summary.normalized.tsv" \
      | sort -t "\$(printf '\t')" -k6,6nr -k3,3n -k4,4n >> "\$summary_out"
  fi

  shopt -s nullglob
  fafiles=( "\$INDIR/${sample_id}.hits_"*.center_*.fa )

  if [ \${#fafiles[@]} -eq 0 ]; then
    exit 0
  fi
  for fa in "\${fafiles[@]}"; do
    bn=\$(basename "\$fa")

    # extract hits_<n>
    hit_group=\$(echo "\$bn" | sed -n 's/.*\\.\\(hits_[0-9]\\+\\)\\..*/\\1/p')
    n=\$(echo "\$hit_group" | sed -n 's/hits_\\([0-9]\\+\\)/\\1/p')

    if [ -z "\$n" ] || [ "\$n" -lt 1 ]; then
      n=1
      hit_group="hits_1"
    fi

    outfa="\$OUTDIR/\${bn%.fa}.chunks.fa"

    awk -v N="\$n" '
      function flush_record(   len, base, rem, i, pos, clen, chunk, hdr2) {
        if (hdr == "") return
        gsub(/[ \t\r]/, "", seq)
        len = length(seq)

        if (N <= 1 || len == 0) {
          print hdr
          print seq
          return
        }

        base = int(len / N)
        rem  = len % N
        pos = 1

        for (i=1; i<=N; i++) {
          clen = base + (i <= rem ? 1 : 0)
          chunk = substr(seq, pos, clen)
          hdr2 = hdr "|chunk_" i "_of_" N "|chunk_len_" clen "|parent_len_" len
          print hdr2
          print chunk
          pos += clen
        }
      }

      BEGIN { hdr=""; seq="" }
      /^>/ {
        flush_record()
        hdr = \$0
        seq = ""
        next
      }
      { seq = seq \$0 }
      END { flush_record() }
    ' "\$fa" > "\$outfa"

    printf "%s\t%s\t%s\t%s\t%s\n" \
      "${sample_id}" "\$bn" "\$hit_group" "\$n" "\$(basename "\$outfa")" >> "\$manifest"
  done
  """
}
workflow SCAAV_SPLIT_PEAK_READS {
  take:
    in_ch

  main:
    chunked = SPLIT_PEAK_FASTA_PER_SAMPLE(in_ch)

  emit:
    chunked
}

