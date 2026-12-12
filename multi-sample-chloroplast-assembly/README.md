# Development of a Computational Workflow for DNA Sequence Reconstruction Based on Multi-Sample Data

A Nextflow-based bioinformatics pipeline for reconstructing and analyzing chloroplast genome sequences from multiple samples. The pipeline integrates sequencing data preprocessing, per-sample plastome reconstruction, reference-based mapping, multisample sequence projection, *multiple sequence alignment*, and genetic variation analysis.

## Project Description

This project presents a computational workflow designed to integrate the major stages of multisample chloroplast genome reconstruction and comparative analysis into a single automated pipeline using Nextflow.

Each sample is processed independently to generate a plastome assembly. The resulting assemblies are then compared against a selected reference assembly. Mapping results are used to filter contigs and project nucleotide sequences onto shared reference coordinates before performing sequence alignment and genetic variation analysis.

The pipeline is implemented using Nextflow DSL2 for workflow orchestration and SLURM as the job scheduler in a High-Performance Computing (HPC) environment.

## Objectives

- Preprocess paired-end sequencing data.
- Reconstruct the plastome sequence of each sample using GetOrganelle.
- Map sample assemblies against a selected reference assembly using minimap2.
- Filter contigs based on alignment length, query coverage, sequence divergence, and mapping quality (MAPQ).
- Project multisample sequences onto shared reference coordinates.
- Perform *multiple sequence alignment* using MAFFT.
- Identify and summarize genetic variations, including substitutions, insertions, and deletions.

## Technologies Used

| Technology | Function |
|---|---|
| Nextflow DSL2 | Workflow orchestration and process management |
| SLURM | Job scheduling and resource management on HPC systems |
| FastQC | Sequencing read quality assessment |
| fastp | Read preprocessing, adapter detection, and trimming |
| GetOrganelle | Organelle genome reconstruction |
| SPAdes | Assembly engine used within the GetOrganelle workflow |
| minimap2 | Mapping sample assemblies against the reference assembly |
| BLAST+ | Sequence similarity search for identifying inverted repeat candidates |
| MAFFT | Multiple sequence alignment |
| QUAST | Genome assembly quality assessment |
| Python 3 | Contig filtering, sequence projection, and genetic variation analysis |

## Directory Structure

```text
pipeline_penelitian/
├── main.nf
├── nextflow.config
├── modules/
│   ├── preprocessing.nf
│   ├── reconstruct_sample.nf
│   ├── mapping.nf
│   ├── filtering_alignment.nf
│   └── analyze_variants.nf
├── scripts/
│   ├── filtering_alignment.py
│   └── visualisasi.py
├── data/
├── results/
├── work/
└── README.md
```

## Pipeline Workflow

The pipeline consists of six main stages:

### 1. Preprocessing

FastQC is used to assess read quality before and after trimming. The fastp tool detects adapters in paired-end reads, performs read trimming, and generates processed FASTQ files for subsequent reconstruction.

### 2. Per-Sample Reconstruction

GetOrganelle is executed independently for each sample using the `embplant_pt` configuration, with k-mer values of `21,45,65,85,105` and `-R 15`.

The resulting plastome assemblies are stored separately for each sample. QUAST is subsequently used to assess assembly quality.

### 3. Mapping to the Reference

Each non-reference sample assembly is mapped against the selected reference assembly using minimap2 with the `asm5` preset.

The mapping results are generated in Pairwise mApping Format (PAF), which contains alignment information used in the subsequent filtering and sequence projection stages.

### 4. Filtering and Multisample Sequence Projection

The `filtering_alignment.py` script processes the mapping results to identify and retain contigs that meet the specified filtering criteria.

The selected contigs are then used to project nucleotide sequences onto shared reference coordinates. This stage also handles base conflicts, generates assembly reports, and identifies candidate Small Single-Copy (SSC) regions based on alignment information.

### 5. Multiple Sequence Alignment

The projected multisample sequences are aligned using MAFFT. The alignment results are generated in CLUSTAL format to facilitate comparative analysis across samples.

### 6. Genetic Variation Analysis

The `visualisasi.py` script analyzes the multiple sequence alignment by comparing each sample against the reference sequence.

The analysis identifies and summarizes genetic variations, including substitutions, insertions, and deletions. Detailed and summarized variation reports are generated in TSV and CSV formats.

## Requirements

The pipeline is designed to run in an HPC environment with SLURM support, Nextflow DSL2, Python 3, and the required bioinformatics software.

The following software must be available in the execution environment:

- Java (compatible with the installed Nextflow version).
- Nextflow DSL2.
- SLURM workload manager.
- FastQC.
- fastp.
- GetOrganelle and its dependencies.
- minimap2.
- BLAST+.
- MAFFT.
- QUAST.
- Python 3.

Software module names, installation paths, and execution configurations may need to be adjusted according to the HPC environment.

The configuration provided in this repository uses module names and installation paths specific to the original computing environment.

## Input Data Format

The pipeline accepts paired-end sequencing data in gzip-compressed FASTQ format (`.fastq.gz`).

Input files must follow the naming convention below:

```text
data/
├── SAMPLE1_1.fastq.gz
├── SAMPLE1_2.fastq.gz
├── SAMPLE2_1.fastq.gz
├── SAMPLE2_2.fastq.gz
└── SAMPLE3_1.fastq.gz
    SAMPLE3_2.fastq.gz
```

Replace `SAMPLE1`, `SAMPLE2`, and `SAMPLE3` with the corresponding sample IDs.

Each sample must have a matching pair of R1 and R2 FASTQ files.

The reference sample must be included in the list of processed samples. Its assembly must contain exactly one FASTA record for the filtering and sequence projection stage.

## Running the Pipeline

### 1. Prepare the Input Data

Place all paired-end FASTQ files in the `data/` directory, following the required naming convention.

Make sure that each sample has corresponding R1 and R2 files.

### 2. Run the Pipeline

The following example runs the pipeline using three samples, with `SAMPLE1` selected as the reference:

```bash
nextflow run main.nf \
    --data data \
    --samples SAMPLE1,SAMPLE2,SAMPLE3 \
    --reference SAMPLE1 \
    --run_id eksperimen_001 \
    -resume
```

Replace the sample IDs with those corresponding to the input FASTQ filenames.

The `--run_id` parameter specifies the name of the output directory for each pipeline execution.

The current configuration uses SLURM as the executor with the `short` partition. Ensure that this partition is available on the target HPC system.

The `-resume` option allows Nextflow to reuse previously completed process results from its cache when the corresponding inputs, configurations, and execution conditions remain valid. Processes may still be executed again if their cached results are no longer valid.

An example SLURM execution command is provided in `command_run.sh`.

### 3. Check the Results

Pipeline outputs are organized under the `results/` directory according to the specified run ID.

The expected directory structure is illustrated below:

```text
results/
└── eksperimen_001/
    ├── SAMPLE1/
    ├── SAMPLE2/
    ├── SAMPLE3/
    ├── mapping/
    ├── alignment_result/
    └── hasil_variasi/
```

The actual directory structure depends on the output configuration and `publishDir` settings defined in each Nextflow module.

Some intermediate files generated during preprocessing and reconstruction may remain in the Nextflow `work/` directory rather than being published to the main results directory.

## Main Outputs

### 1. Filtering and Assembly Reports

| Output File | Description |
|---|---|
| `contig_filter_report.tsv` | Filtering status and alignment metrics for each contig. |
| `sample_assembly_report.tsv` | Summary of reference coverage, ambiguous nucleotide positions (N), base conflicts, and insertion events. |
| `ssc_detection_report.tsv` | Information on SSC region candidates and their relative orientation based on mapping results. |

### 2. Multisample Sequence Alignment

| Output File | Description |
|---|---|
| `multisample_sequences.fasta` | Multisample sequences projected onto shared reference coordinates. |
| `alignment.aln` | Multiple sequence alignment results in CLUSTAL format. |

### 3. Genetic Variation Analysis

| Output File | Description |
|---|---|
| `detail_variasi.tsv` | Detailed genetic variation results in TSV format. |
| `detail_variasi.csv` | Detailed genetic variation results in CSV format. |
| `ringkasan_variasi.tsv` | Summary of substitution, insertion, and deletion events in TSV format. |
| `ringkasan_variasi.csv` | Summary of substitution, insertion, and deletion events in CSV format. |
| `alignment.txt` | Alignment representation with markers indicating variable positions. |
| `info_alignment.txt` | Reference information and alignment characteristics. |

## Notes

- The quality and completeness of each reconstructed plastome depend on sequencing read quality, sequencing coverage, and assembly parameters.
- Sequences projected onto reference coordinates should not be considered complete and validated genome assemblies without further evaluation.
- Inverted repeat detection and SSC orientation assessment are based on alignment results and should be interpreted alongside assembly quality and biological evidence.
- The pipeline should be tested using appropriate datasets before its results are used to support biological conclusions.
- The reference assembly serves as the coordinate framework for multisample sequence projection and comparative analysis.

## Development

This repository contains the pipeline implementation and analysis scripts developed for the research.

Future development may focus on improving the integration of multisample reconstruction and comparative analysis, supporting the detection of genome structural variations, testing the workflow against benchmark datasets, and evaluating reconstruction accuracy and computational performance.
