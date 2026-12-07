// modules/scaav_align_chunks_depth/main.nf
nextflow.enable.dsl=2

process ALIGN_CHUNKS_AND_DEPTH_PER_SAMPLE {
  tag "${sample_id}"
  publishDir "${params.outdir}/align_depth", mode: 'copy'

  input:
    tuple val(sample_id), path(pbmm2_index), path(chunks_dir)

  output:
    tuple val(sample_id), path("align_depth_${sample_id}")

  script:
  """
  set -euo pipefail

  INDEX="${pbmm2_index}"
  INDIR="${chunks_dir}"
  OUTDIR="align_depth_${sample_id}"
  mkdir -p "\$OUTDIR"

  PRESET="${params.pbmm2_preset ?: 'CCS'}"
  THREADS="${params.pbmm2_threads ?: 8}"
  SORT_THREADS="${params.pbmm2_sort_threads ?: 2}"

  manifest="\$OUTDIR/${sample_id}.pbmm2_depth_manifest.tsv"
  printf "sample_id\tinput_chunks_fa\tpreset\tthreads\tsort_threads\tbam\tdepth\n" > "\$manifest"

  shopt -s nullglob
  fafiles=( "\$INDIR/${sample_id}.hits_"*.center_*.chunks.fa )

  # If nothing to align, succeed cleanly
  if [ \${#fafiles[@]} -eq 0 ]; then
    exit 0
  fi

  for fa in "\${fafiles[@]}"; do
    bn=\$(basename "\$fa")
    base=\${bn%.fa}

    bam="\$OUTDIR/\${base}.bam"
    depth="\$OUTDIR/\${base}.depth.txt"

    # Correct pbmm2 syntax: output BAM is positional
    pbmm2 align "\$INDEX" "\$fa" "\$bam" \\
      --preset "\$PRESET" \\
      --sort \\
      -j "\$THREADS" \\
      -J "\$SORT_THREADS"

    samtools index "\$bam"
    samtools depth -aa "\$bam" > "\$depth"

    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \\
      "${sample_id}" "\$bn" "\$PRESET" "\$THREADS" "\$SORT_THREADS" "\$(basename "\$bam")" "\$(basename "\$depth")" >> "\$manifest"
  done
  """
}
workflow SCAAV_ALIGN_CHUNKS_DEPTH {
  take:
    in_ch

  main:
    aligned = ALIGN_CHUNKS_AND_DEPTH_PER_SAMPLE(in_ch)

  emit:
    aligned
}
