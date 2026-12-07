#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/*
 * Parameters
 */
params.input_samples        = params.input_samples ?: null
params.outdir               = params.outdir        ?: "results"

// BLAST params
params.blast_task           = params.blast_task    ?: "blastn"
params.blast_outfmt         = params.blast_outfmt  ?: "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore"

// pbmm2 params
params.pbmm2_threads        = params.pbmm2_threads ?: 8
params.pbmm2_sort_threads   = params.pbmm2_sort_threads ?: 2
params.pbmm2_preset         = params.pbmm2_preset  ?: "CCS"

// KDE params
params.kde_script           = params.kde_script ?: "${projectDir}/assets/KDE_script.R"
params.kde_min_scales       = params.kde_min_scales ?: 2
params.kde_grid_n           = params.kde_grid_n ?: 512
params.kde_prom_frac        = params.kde_prom_frac ?: 0.01
params.kde_merge_frac       = params.kde_merge_frac ?: 0.01
params.kde_report_window    = params.kde_report_window ?: 50

// Plateau-change params (default: automatic)
params.plateau_window_points = params.plateau_window_points ?: null
params.plateau_min_change    = params.plateau_min_change    ?: null
params.plateau_cluster_gap   = params.plateau_cluster_gap   ?: null
params.plateau_max_changes   = params.plateau_max_changes   ?: 20

if( !params.input_samples ) {
  error "Missing --input_samples"
}

/*
 * Include modules, in the order of the final report
 *
 *   1. Sample QC
 *   2. BLAST hit-count summary
 *   3. Fragment-length peaks (KDE)
 *   4. Peak read extraction
 *   5. Depth of partial species
 *   6. Plateau changes
 */
include { SCAAV_SAMPLE_QC }          from './modules/scaav_sample_qc/main.nf'
include { SCAAV_FRAG_BLAST }         from './modules/scaav_frag_blast/main.nf'
include { SCAAV_GROUP_BY_HITS }      from './modules/scaav_group_by_hits/main.nf'
include { SCAAV_PEAK_ANALYSIS }      from './modules/scaav_peak_analysis/main.nf'
include { SCAAV_MERGE_CLOSE_PEAKS }  from './modules/scaav_merge_close_peaks/main.nf'
include { SCAAV_EXTRACT_PEAK_READS } from './modules/scaav_extract_peak_reads/main.nf'
include { SCAAV_SPLIT_PEAK_READS }   from './modules/scaav_split_peak_reads/main.nf'
include { SCAAV_ALIGN_CHUNKS_DEPTH } from './modules/scaav_align_chunks_depth/main.nf'
include { SCAAV_PLATEAU_CHANGES }    from './modules/scaav_plateau_changes/main.nf'
include { SCAAV_FINAL_REPORT }       from './modules/scaav_final_report/main.nf'

/*
 * Read input_samples.tsv
 *
 * Expected columns:
 *   sample_id
 *   path_basename
 *   aav_length
 *   list_blast_hit
 *   min_num_reads
 *   file_aav_goi_fasta
 *   file_fullAAV_pacbio_index
 *   file_pacbio_hifi_bamfile
 */
Channel
  .fromPath(params.input_samples)
  .splitCsv(header: true, sep: '\t')
  .map { row ->
    def base = row.path_basename.toString()

    tuple(
      row.sample_id.toString(),
      row.aav_length?.toString(),
      row.list_blast_hit?.toString(),
      row.min_num_reads?.toString(),
      file("${base}/${row.file_aav_goi_fasta}"),
      file("${base}/${row.file_fullAAV_pacbio_index}"),
      file("${base}/${row.file_pacbio_hifi_bamfile}")
    )
  }
  .set { samples_ch }

workflow {

  /*
   * Derived channels
   */
  hits_list_ch = samples_ch.map { sid, aavLen, hitsList, minNumReads, goiFa, fullAAVIdx, bam ->
    tuple(sid, hitsList)
  }

  aav_length_ch = samples_ch.map { sid, aavLen, hitsList, minNumReads, goiFa, fullAAVIdx, bam ->
    tuple(sid, aavLen)
  }

  min_num_reads_ch = samples_ch.map { sid, aavLen, hitsList, minNumReads, goiFa, fullAAVIdx, bam ->
    tuple(sid, minNumReads)
  }

  pbmm2_index_ch = samples_ch.map { sid, aavLen, hitsList, minNumReads, goiFa, fullAAVIdx, bam ->
    tuple(sid, fullAAVIdx)
  }

  qc_input_ch = samples_ch.map { sid, aavLen, hitsList, minNumReads, goiFa, fullAAVIdx, bam ->
    tuple(sid, aavLen, fullAAVIdx, bam)
  }

  /*
   * 1) Sample QC
   *
   * Total reads and read-length histograms from the original PacBio HiFi BAM,
   * and depth of the full AAV reference.
   */
  qc_res = SCAAV_SAMPLE_QC(qc_input_ch)

  bam_count_ch = qc_res.total_reads
    .map { sid, count_file ->
      tuple(sid, count_file.text.trim())
    }
  /*
   * 2) BLAST hit-count summary
   */
  blast_res = SCAAV_FRAG_BLAST(samples_ch)

  // Group reads by hit count
  group_input = hits_list_ch
    .join(blast_res.reads_fa)
    .join(blast_res.merged)
    .map { sid, hitsList, readsFasta, mergedBlast ->
      tuple(sid, hitsList, readsFasta, mergedBlast)
    }

  group_res = SCAAV_GROUP_BY_HITS(group_input)

  /*
   * 3) Fragment-length peaks (KDE)
   *
   * sample_total_reads is from the original PacBio HiFi BAM.
   * min_num_reads is a per-sample reporting and plotting cutoff.
   */
  peak_input = aav_length_ch
    .join(min_num_reads_ch)
    .join(bam_count_ch)
    .join(group_res.grouped)
    .map { sid, aavLen, minNumReads, totalReads, groups_dir ->
      tuple(sid, aavLen, totalReads, minNumReads, groups_dir)
    }

  peak_res = SCAAV_PEAK_ANALYSIS(peak_input)

  // Merge close peaks
  merge_res = SCAAV_MERGE_CLOSE_PEAKS(peak_res.peaks)

  /*
   * 4) Peak read extraction
   */
  extract_input = group_res.grouped
    .join(merge_res.merged)
    .map { sid, groups_dir, peaks_merged_dir ->
      tuple(sid, groups_dir, peaks_merged_dir)
    }

  extract_res = SCAAV_EXTRACT_PEAK_READS(extract_input)

  // Split extracted reads into chunks
  split_res = SCAAV_SPLIT_PEAK_READS(extract_res.extracted)

  /*
   * 5) Depth of partial species
   *
   * Align the chunks of every detected partial to the full AAV reference.
   */
  align_input = pbmm2_index_ch
    .join(split_res.chunked)
    .map { sid, pbmm2_index, chunks_dir ->
      tuple(sid, pbmm2_index, chunks_dir)
    }

  align_res = SCAAV_ALIGN_CHUNKS_DEPTH(align_input)

  /*
   * 6) Plateau changes
   *
   * Detect plateau changes in the depth profile of every partial.
   */
  plateau_res = SCAAV_PLATEAU_CHANGES(align_res.aligned)

  /*
   * 7) Final per-sample report (HTML and PDF)
   *
   * Sections of the report follow steps 1 to 6.
   */
  report_input = qc_res.total_reads
    .join(qc_res.qc)
    .join(blast_res.merged)
    .join(peak_res.peaks)
    .join(split_res.chunked)
    .join(align_res.aligned)
    .join(plateau_res.plateau)

  report_res = SCAAV_FINAL_REPORT(report_input)

  /*
   * Outputs
   */
  emit:
    qc_res.total_reads
    qc_res.qc
    blast_res.merged
    group_res.grouped
    peak_res.peaks
    merge_res.merged
    extract_res.extracted
    split_res.chunked
    align_res.aligned
    plateau_res.plateau
    report_res.per_sample
}

                                                                
