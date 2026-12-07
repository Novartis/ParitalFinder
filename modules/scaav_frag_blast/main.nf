// modules/scaav_frag_blast/main.nf
nextflow.enable.dsl=2

/*
 * Module: SCAAV_FRAG_BLAST
 *
 * Input channel (samples_ch):
 *   tuple(
 *     sample_id,
 *     aav_length,
 *     list_blast_hit,
 *     min_num_reads,
 *     file_aav_goi_fasta,
 *     file_fullAAV_pacbio_index,
 *     file_pacbio_hifi_bamfile
 *   )
 *
 * Outputs:
 *   - reads_fa: tuple(sample_id, <sample_id>.reads.fasta)
 *   - merged  : tuple(sample_id, <sample_id>.blast.all.tsv)
 *
 * Notes:
 *   - aav_length, list_blast_hit, and min_num_reads are carried in the input tuple
 *     for pipeline consistency but are not used directly in this module.
 */

process MAKE_BLASTDB {
  tag "${sample_id}"
  publishDir "${params.outdir}/blastdb", mode: 'copy'

  input:
    tuple val(sample_id), path(goi_fasta)

  output:
    tuple val(sample_id), path("blastdb")

  cpus 2

  script:
  """
  set -euo pipefail

  mkdir -p blastdb
  makeblastdb -in "${goi_fasta}" -dbtype nucl -out blastdb/db
  cp "${goi_fasta}" blastdb/reference.fasta
  """
}
process BAM_TO_FASTA {
  tag "${sample_id}"
  publishDir "${params.outdir}/reads_fasta", mode: 'copy'

  input:
    tuple val(sample_id), path(hifi_bam)

  output:
    tuple val(sample_id), path("${sample_id}.reads.fasta")

  cpus 4

  script:
  """
  set -euo pipefail

  samtools fasta -@ ${task.cpus} "${hifi_bam}" > "${sample_id}.reads.fasta"
  """
}

process BLAST_ALL_READS {
  tag "${sample_id}"
  publishDir "${params.outdir}/blast_merged", mode: 'copy'

  input:
    tuple val(sample_id), path(reads_fasta), path(blastdb_dir)

  output:
    tuple val(sample_id), path("${sample_id}.blast.all.tsv")

  cpus 4

  script:
  """
  set -euo pipefail

  DB="${blastdb_dir}/db"

  ${params.blast_task} \\
    -query "${reads_fasta}" \\
    -db "\$DB" \\
    -outfmt '${params.blast_outfmt}' \\
    -num_threads ${task.cpus} \\
    > "${sample_id}.blast.all.tsv"
  """
}
workflow SCAAV_FRAG_BLAST {

  take:
    samples_ch

  main:
    goi_fa_ch = samples_ch.map { sid, aavLen, hitsList, minNumReads, goiFa, monIdx, bam ->
      tuple(sid, goiFa)
    }

    bam_ch = samples_ch.map { sid, aavLen, hitsList, minNumReads, goiFa, monIdx, bam ->
      tuple(sid, bam)
    }

    blastdb = MAKE_BLASTDB(goi_fa_ch)
    reads_fa = BAM_TO_FASTA(bam_ch)

    blast_input = reads_fa
      .join(blastdb)
      .map { sid, readsFasta, blastdbDir ->
        tuple(sid, readsFasta, blastdbDir)
      }

    merged = BLAST_ALL_READS(blast_input)

  emit:
    reads_fa
    merged
}
