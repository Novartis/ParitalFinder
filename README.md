# PartialFinder

**PartialFinder** is a Nextflow pipeline for detecting and characterizing partial recombinant adeno-associated virus (rAAV) genome species from PacBio HiFi sequencing data.

The pipeline identifies partial genome species based on the number of BLAST hits against a gene of interest (GOI) and PacBio read-length distributions. Candidate species are identified using kernel density estimation (KDE), extracted and aligned to the full AAV reference, and characterized using sequencing depth and plateau-change analysis.

## Workflow

The main analysis steps are:

1. **Sample QC** - summarize read counts, read-length distributions, and coverage of the full AAV genome.
2. **BLAST analysis** - BLAST reads against the gene of interest and group reads by number of hits.
3. **Fragment detection** - identify read-length peaks using KDE.
4. **Read extraction** - extract reads associated with each detected peak.
5. **Depth analysis** - align candidate partial species to the full AAV reference and calculate sequencing depth.
6. **Plateau-change analysis** - identify changes in depth that help characterize the structure of partial genomes.
7. **Reporting** - generate HTML and PDF reports for each sample.

## Requirements

partialFinder requires:

- Nextflow (tested with 24.10.5)
- BLAST+ (tested with 2.14.1)
- R (tested with 4.5.1)
- samtools
- pbmm2
- seqtk

Required R packages include:

- ggplot2
- data.table
- gridExtra
- png

## Input

Samples are specified in a tab-separated samplesheet (`input_samples.tsv`) with one row per sample.
Required columns:

| Column | Description |
|---|---|
| `sample_id` | Unique sample identifier |
| `aav_length` | Full-length AAV genome length in bp |
| `list_blast_hit` | BLAST hit-count groups to analyze, e.g. `[1,2]` |
| `min_num_reads` | Minimum number of reads required to report a peak |
| `file_aav_goi_fasta` | FASTA file containing the gene of interest |
| `file_fullAAV_pacbio_index` | pbmm2 index (`.mmi`) of the full AAV genome |
| `file_pacbio_hifi_bamfile` | PacBio HiFi BAM file |
| `path_basename` | Absolute path containing the input files |

## Run partialFinder

```bash
nextflow run main.nf \
    --input_samples input_samples.tsv \
    --outdir results \
    -resume
```

To check the workflow configuration without running the analysis:

```bash
nextflow run main.nf \
    --input_samples input_samples.tsv \
    -preview
```

## Output
Results are written to the directory specified by `--outdir`.

Important outputs include:

- sample QC statistics and plots
- BLAST hit-count summaries
- detected fragment-length peaks
- reads associated with each partial species
- alignment and depth profiles
- detected plateau changes
- per-sample HTML and PDF reports

The final report for each sample is located under:

```text
final_report/samples/report_<sample_id>/
|-- index.html
`-- report_<sample_id>.pdf
```

Open `index.html` from within its report directory because figures are referenced using relative paths.

## Documentation

For detailed descriptions of parameters, workflow modules, output files, plateau-change detection, and troubleshooting, see the **partialFinder User Guide**.

## Citation

If you use partialFinder in your research, please cite the associated publication.
Yu Liu,Chunping Qiao, Marianne Goodwin, Edward Towers, Erik Barton, Detection and Characterization of Recurrent Recombinant AAV Partial Genomes from PacBio HiFi Sequencing Using PartialFinder.
Manuscript under review.
