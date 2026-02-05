# final-project-template-jamiek-s
final-project-template-jamiek-s created by GitHub Classroom
# ATAC-seq Analysis Pipeline

## Project Overview

This Nextflow pipeline performs comprehensive ATAC-seq (Assay for Transposase-Accessible Chromatin using sequencing) analysis to identify differentially accessible chromatin regions between wild-type (WT) and knockout (KO) conditions in dendritic cells.

### Publication Source and Data Description

**Publication Title**: The histone deacetylase HDAC1 controls dendritic cell development and anti-tumor immunity  
**Journal**: Cell Reports  
**DOI**: S2211-1247(24)00636-3  
**PubMed ID**: [38829740](https://pubmed.ncbi.nlm.nih.gov/38829740/)  
**Publication Date**: June 2, 2024

#### Scientific Background

This project analyzes ATAC-seq data from a study investigating the impact of histone deacetylation on dendritic cells by genetically deleting histone deacetylase 1 (HDAC1) or HDAC2 in hematopoietic progenitors and CD11c-expressing cells. The study examines how chromatin modifications, specifically histone deacetylation by HDAC1, modulate dendritic cell development and subset differentiation.

Dendritic cells are critical immune cells that act as messengers between the innate and adaptive immune systems. DC progenitors adapt their transcriptional program during development, generating different subsets. Understanding how chromatin accessibility changes in these cells helps reveal which genes are available for transcription and how gene regulation differs between wild-type and HDAC1-deficient conditions.

The study focuses on three major dendritic cell subtypes:
- **cDC1 (conventional dendritic cells type 1)**: Specialized in cross-presentation of antigens to CD8+ T cells
- **cDC2 (conventional dendritic cells type 2)**: Specialized in direct antigen presentation to CD4+ T cells  
- **pDC (plasmacytoid dendritic cells)**: Specialized in rapid interferon production during viral infections

#### Key Findings from the Publication

While HDAC2 is not critical for DC development, HDAC1 deletion impairs pro-pDC and mature pDC generation and affects ESAM+cDC2 differentiation from tDCs and pre-cDC2s, whereas cDC1s are unchanged. This demonstrates that HDAC1 plays a crucial, non-redundant role in specific dendritic cell lineages.

Multi-omics analyses reveal that HDAC1 controls expression, chromatin accessibility, and histone acetylation of the transcription factors IRF4, IRF8, and SPIB required for efficient development of cDC2 subsets.

#### Data Source Details

The sequencing data was generated using ATAC-seq (Assay for Transposase-Accessible Chromatin using sequencing), a technique that uses a hyperactive Tn5 transposase to preferentially insert sequencing adapters into open (accessible) chromatin regions. Areas of accessible chromatin typically indicate active regulatory regions such as promoters, enhancers, and transcription factor binding sites.

**Organism**: *Mus musculus* (Mouse)  
**Genotypes Compared**:
- **H1fl/fl (Wild-type/Control)**: Mice with functional HDAC1
- **H1ΔMx (Knockout)**: Mice with HDAC1 deleted in hematopoietic cells (treated with poly(I:C) to induce deletion)

**Sequencing Platform**: Illumina  
**Read Type**: Single-end sequencing  
**Reference Genome**: GRCm38 (mm10)  

**Sample Information**:
- **8 total samples**: 4 wild-type (WT/H1fl/fl) and 4 knockout (KO/H1ΔMx) samples
- **2 cell types analyzed**: cDC1 and cDC2 dendritic cells (sorted from spleen)
- **2 biological replicates** per condition per cell type
- **Data Repository**: European Nucleotide Archive (ENA) / NCBI Sequence Read Archive (SRA)
- **Accession Numbers**: SRR28895183-SRR28895190

#### Experimental Design

The dataset follows a 2x2 factorial design comparing two genotypes across two cell types:

| Sample ID | Cell Type | Condition | Replicate | SRA Accession |
|-----------|-----------|-----------|-----------|---------------|
| cDC1_WT1  | cDC1      | Wild-type (H1fl/fl) | 1         | SRR28895190   |
| cDC1_WT2  | cDC1      | Wild-type (H1fl/fl) | 2         | SRR28895186   |
| cDC1_KO1  | cDC1      | HDAC1 KO (H1ΔMx)  | 1         | SRR28895188   |
| cDC1_KO2  | cDC1      | HDAC1 KO (H1ΔMx)  | 2         | SRR28895184   |
| cDC2_WT1  | cDC2      | Wild-type (H1fl/fl) | 1         | SRR28895189   |
| cDC2_WT2  | cDC2      | Wild-type (H1fl/fl) | 2         | SRR28895185   |
| cDC2_KO1  | cDC2      | HDAC1 KO (H1ΔMx)  | 1         | SRR28895187   |
| cDC2_KO2  | cDC2      | HDAC1 KO (H1ΔMx)  | 2         | SRR28895183   |

This design allows for:
1. **Differential accessibility analysis** between WT and HDAC1 KO conditions
2. **Cell type-specific analysis** (cDC1 vs cDC2 responses to HDAC1 loss)
3. **Biological replication** for statistical robustness
4. **Technical quality assessment** through concordance between replicates

#### Key Results from the Publication's ATAC-seq Analysis

When comparing cells of both genotypes, the study identified a total of 1,863 differentially accessible regions (DARs) in cDC1s and 843 DARs in cDC2s (p < 0.01). These numbers provide a benchmark for your own analysis.

In cDC1s, the study identified genes including Cd8a, Maged1, and Ccr2 as having both increases in chromatin accessibility and gene expression. In cDC2s, they identified genes such as Nectin2, Csf3r, Celf4, and importantly, the PU.1-related transcription factor Spib.

Notably, the Spib promoter region was closed in all cDC1 samples but was accessible only in the cDC2 population when lacking HDAC1, demonstrating cell type-specific chromatin remodeling.

cDC2 DARs showed highly significant enrichment for PU.1, SPIB, IRF4, and IRF8 binding motifs, suggesting a functional association between HDAC1 and these transcription factors in this population.

#### Why ATAC-seq for This Study?

ATAC-seq is the method of choice for studying chromatin accessibility because it:
- Requires minimal input material (500-50,000 cells) - critical for rare sorted DC populations
- Provides high resolution mapping of regulatory elements
- Reveals transcription factor footprints
- Maps nucleosome positioning
- Identifies active regulatory regions genome-wide

The technique reveals which parts of the genome are "open" and accessible to transcription factors and other DNA-binding proteins. By comparing HDAC1-deficient cells to wild-type, the study demonstrates that fluctuations in chromatin accessibility were generally directly associated with similar changes in H3K27Ac levels at the same sites, linking histone deacetylase activity to chromatin structure and gene regulation in dendritic cell development.

---

## Pipeline Workflow

The pipeline implements the following steps:

### 1. **Data Acquisition**
- Downloads FASTQ files from EBI/SRA FTP servers
- Samples defined in `samplesheet.csv`

### 2. **Quality Control**
- FastQC analysis on raw reads
- Adapter trimming with Trimmomatic
- Quality filtering 

### 3. **Alignment**
- Builds Bowtie2 index from reference genome
- Aligns reads using ATAC-seq specific parameters
- Sorts and indexes BAM files

### 4. **ATAC-seq Specific Processing**
- **Removes mitochondrial DNA alignments** (critical for ATAC-seq)
- Re-sorts and re-indexes filtered BAM files

### 5. **Quality Control Metrics**
- **TSS Enrichment Score**: Measures signal enrichment at transcription start sites
- **FRiP Score (Fraction of Reads in Peaks)**: Percentage of reads overlapping called peaks
- Alignment statistics via samtools flagstat
- Sample correlation analysis

### 6. **Peak Calling**
- HOMER makeTagDirectory (creates tag directories from BAM files)
- HOMER findPeaks (identifies accessible chromatin regions)
- Converts peaks to BED format

### 7. **Differential Accessibility Analysis**
- Compares WT vs KO conditions using HOMER getDifferentialPeaks
- Identifies significantly different accessible regions

### 8. **Peak Annotation**
- Annotates all peaks with genomic features (genes, promoters, introns, etc.)
- Annotates differential peaks separately

### 9. **Motif Analysis**
- HOMER findMotifsGenome on differential peaks
- Identifies enriched transcription factor binding motifs

### 10. **Aggregated Reporting**
- MultiQC report combining all QC metrics

---

## Prerequisites

### Required Software
- **Nextflow** (version 25.04.6 or later)
- **Singularity** (for containerized execution)
- Access to an SGE cluster (configured for BU SCC)

### Required Files
1. **Reference Genome**: Mouse genome (GRCm38/mm10) in FASTA format
2. **GTF Annotation**: Gene annotation file (GRCm38)
3. **Sample Sheet**: CSV file with sample names and FTP URLs

---

## Installation and Setup

### 1. Clone the Repository

```bash
git clone <your-repository-url>
cd final-project-template
```

### 2. Prepare Reference Files

Download the mouse reference genome and annotation:

```bash
# Create reference directory
mkdir -p refs

# Download genome 

# Download GTF annotation
```

### 3. Configure Sample Sheet

Create or verify your `samplesheet.csv`:

```csv
sample,ftp
cDC1_WT1,ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR288/090/SRR28895190/SRR28895190.fastq.gz
cDC2_WT1,ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR288/089/SRR28895189/SRR28895189.fastq.gz
cDC1_KO1,ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR288/088/SRR28895188/SRR28895188.fastq.gz
cDC2_KO1,ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR288/087/SRR28895187/SRR28895187.fastq.gz
cDC1_WT2,ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR288/086/SRR28895186/SRR28895186.fastq.gz
cDC2_WT2,ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR288/085/SRR28895185/SRR28895185.fastq.gz
cDC1_KO2,ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR288/084/SRR28895184/SRR28895184.fastq.gz
cDC2_KO2,ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR288/083/SRR28895183/SRR28895183.fastq.gz
```

### 4. Update Configuration

Edit `nextflow.config` to set paths to your reference files:

```groovy
params {
    adapter_fa = "/projectnb/bf528/materials/project-3-chipseq/refs/TruSeq3-SE.fa"
    genome = "/path/to/your/GRCm38.primary_assembly.genome.fna"
    gtf = "/path/to/your/GRCm38.primary_assembly.annotation.gtf"
    ucsc_genes = "/path/to/your/GRCm38genes.bed"
    samplesheet = "$projectDir/samplesheet.csv"
    outdir = "$projectDir/results/"
}
```

## Running the Pipeline

### Prerequisites Check

Before running the pipeline, ensure you have:

1. **Access to BU SCC (Shared Computing Cluster)**
   - SSH access to the cluster
   - Membership in the bf528 project group
   - Sufficient disk quota (check with `quota -s`)

2. **Nextflow Installation**
   - Nextflow version 25.04.6 or later
   - Available through module system or conda

3. **Singularity/Containerization**
   - Singularity must be available on the cluster
   - Containers will be automatically pulled on first run

### Step-by-Step Execution Guide

#### Step 1: Activate Nextflow Environment

**Use a conda environment**
```bash
# If you have a conda environment with Nextflow installed
conda activate nextflow_latest
```

Verify Nextflow is available:
```bash
nextflow -version
# Should show: N E X T F L O W  version 25.04.6 or later
```
#### Step 2: Verify Configuration Files

**Check your `nextflow.config` file**:

Make sure the paths to reference files are correct:

```bash
# View current configuration
cat nextflow.config
```

Verify these key parameters:
- `params.genome`: Path to GRCm38 reference genome FASTA file
- `params.gtf`: Path to GRCm38 GTF annotation file
- `params.samplesheet`: Path to your sample sheet (usually `$projectDir/samplesheet.csv`)
- `params.outdir`: Output directory (usually `$projectDir/results/`)

**Check your `samplesheet.csv` file**:

```bash
# View sample sheet
cat samplesheet.csv
```

Ensure it contains:
- A header line: `sample,ftp`
- One line per sample with sample name and FTP URL
- All 8 samples from the study

#### Step 2: Running the Pipeline

Run the pipeline with the below command:

```bash
# Start the pipeline with cluster execution and singularity containers
nextflow run main.nf -profile singularity,cluster
```

**What happens during execution:**
1. Nextflow submits jobs to the SGE cluster queue
2. Each job pulls its required Singularity container (first time only)
3. Jobs execute on compute nodes (not the login node)
4. Progress is displayed in your terminal
5. Results are written to the `results/` directory
6. Intermediate files are stored in the `work/` directory

**Expected output in terminal:**
```
N E X T F L O W  ~  version 25.04.6
Launching `main.nf` [adjective_scientist] DSL2 - revision: abc123def

executor >  sge (8)
[xx/xxxxxx] process > DOWNLOAD_FILE (1)     [100%] 8 of 8 ✔
[yy/yyyyyy] process > FASTQC (1)            [100%] 8 of 8 ✔
[zz/zzzzzz] process > TRIMMOMATIC (1)       [100%] 8 of 8 ✔
...
```
#### Step 3: Resuming Interrupted Runs

If the pipeline is interrupted (power loss, job timeout, errors), you can resume from where it stopped:

```bash
# Resume the pipeline - skips completed processes
nextflow run main.nf -profile singularity,cluster -resume
```

#### Step 4: Monitor Pipeline Progress

**Real-time monitoring:**

The terminal displays live updates. You can also:

```bash
# Check SGE queue to see submitted jobs
qstat -u your_username

# View detailed job information
qstat -j job_id

# Check job history
qacct -j job_id
```

**Check the Nextflow log:**

```bash
# View the main log file
tail -f .nextflow.log

# Check for errors
grep ERROR .nextflow.log
```

#### Step 5: Verify Successful Completion

When the pipeline completes successfully, you should see:

```bash
# All processes show 100% completion
Completed at: DD-MMM-YYYY HH:MM:SS
Duration    : Xh Xm Xs
CPU hours   : XX.X
Succeeded   : XX
```

**Verify outputs exist:**

```bash
# Check that results directory was created
ls -lh results/

# Verify key output files
ls -lh results/multiqc_report.html
ls -lh results/differential_peaks/
ls -lh results/motifs/
```

### Expected Runtime and Resource Usage

**Total Pipeline Runtime**: 4-8 hours (varies by cluster load)

**Breakdown by stage**:
- Data download: 30-60 minutes (depends on network speed)
- FastQC: 15-30 minutes
- Trimming: 20-40 minutes  
- Alignment: 2-3 hours (most time-consuming step)
- BAM processing: 30-60 minutes
- Peak calling: 1-2 hours
- Differential analysis: 15-30 minutes
- Motif finding: 30-60 minutes
- MultiQC: 5-10 minutes

**Storage Requirements**:
- Downloaded FASTQ files: ~10-20 GB
- Aligned BAM files: ~15-25 GB
- Work directory (temporary): ~50-100 GB
- Final results: ~5-10 GB

**Computational Resources Per Sample** (auto-managed by config):
- Download: 1 CPU, 4 GB RAM
- Alignment: 8-16 CPUs, 16-32 GB RAM
- Peak calling: 4 CPUs, 8 GB RAM
- Most other processes: 1-4 CPUs, 4-8 GB RAM

### Post-Completion Steps

After successful pipeline completion:

1. **Review the MultiQC report**:
   #view on cluster if you have X11 forwarding
   firefox results/multiqc_report.html
   ```

2. **Check key QC metrics**:
   ```bash
   # View TSS enrichment scores
   cat results/tss_enrichment/*_summary.txt
   
   # View FRiP scores
   cat results/frip/*_summary.txt
   ```

3. **Examine differential peaks**:
   ```bash
   # Count differential peaks
   wc -l results/differential_peaks/WT_vs_KO_differential_peaks.txt
   
   # Preview peak annotations
   head results/differential_annotation/WT_vs_KO_annotated.txt
   ```

4. **Review motif results**:
   ```bash
   # Open motif HTML report
   firefox results/motifs/WT_vs_KO/homerResults.html
   ```

5. **Archive important results**:
   ```bash
   # Create a tarball of final results
   tar -czf atacseq_results.tar.gz results/
   
   # Copy to secure storage
   cp atacseq_results.tar.gz /projectnb/bf528/students/your_username/archives/
   ```

## Output Structure

Results are organized in the `results/` directory:

```
results/
├── multiqc_report.html          # Comprehensive QC report
├── fastqc/                      # Raw read QC
├── trimmed/                     # Trimmed FASTQ files
├── aligned/                     # BAM alignment files
├── filtered_bam/                # Mitochondria-removed BAM files
├── flagstat/                    # Alignment statistics
├── bigwig/                      # Coverage tracks (for visualization)
├── tss_enrichment/              # TSS enrichment scores and plots
│   ├── *_tss_enrichment.txt
│   ├── *_tss_enrichment_summary.txt
│   └── *_tss_profile.png
├── frip/                        # FRiP scores
│   ├── *_frip.txt
│   └── *_frip_summary.txt
├── correlation/                 # Sample correlation plots
├── peaks/                       # Called peaks (BED format)
├── differential_peaks/          # WT vs KO differential peaks
├── peak_annotation/             # Annotated peaks with genomic features
├── differential_annotation/     # Annotated differential peaks
└── motifs/                      # Motif enrichment results
    └── WT_vs_KO/
        ├── homerResults.html
        └── knownResults.txt
```

---

## Key Output Files

### Quality Control
- `multiqc_report.html` - Aggregated QC metrics
- `tss_enrichment/*_summary.txt` - TSS enrichment scores per sample
- `frip/*_summary.txt` - FRiP scores per sample

### Peak Analysis
- `peaks/*_peaks.bed` - Accessible regions for each sample
- `differential_peaks/WT_vs_KO_differential_peaks.txt` - Differentially accessible regions

### Annotation
- `peak_annotation/*_annotated.txt` - Genomic feature annotations
- `differential_annotation/WT_vs_KO_annotated.txt` - Differential peak annotations

### Motif Analysis
- `motifs/WT_vs_KO/homerResults.html` - Interactive motif enrichment results
- `motifs/WT_vs_KO/knownResults.txt` - Known motif enrichment table

---

## Quality Control Thresholds

### TSS Enrichment
- **Good**: TSS enrichment > 7
- **Acceptable**: TSS enrichment 5-7
- **Poor**: TSS enrichment < 5

### FRiP Score
- **Good**: FRiP > 30%
- **Acceptable**: FRiP 20-30%
- **Poor**: FRiP < 20%

---

## Computational Requirements

### Estimated Runtime
- **Total**: 4-8 hours (depending on cluster load)
- **Download**: 30-60 minutes
- **Alignment**: 2-3 hours
- **Peak calling**: 1-2 hours
- **Analysis**: 1-2 hours

### Resource Requirements
- **CPU**: 1-16 cores per process (auto-scaled)
- **Memory**: 4-32 GB per process (auto-scaled)
- **Storage**: ~50-100 GB for intermediate files

---

## Project Deliverables

This section outlines the specific deliverables required for the project and explains how this pipeline generates the necessary outputs to address each requirement.

### 1. Nextflow Workflow Implementation

**Requirement**: A complete Nextflow workflow that implements all analysis steps.

**What This Pipeline Provides**:
- Fully automated workflow from raw data download to final analysis
- Modular design with separate process modules in `modules/` directory
- Configured for BU SCC cluster execution
- Containerized with Singularity for reproducibility
- Resume capability for interrupted runs

**Files Delivered**:
- `main.nf`: Main workflow script
- `nextflow.config`: Configuration file
- `modules/`: Directory containing all process definitions
- `samplesheet.csv`: Sample metadata

---

### 2. README Documentation

**Requirement**: A README.md file describing how to run the pipeline.

**What This File Provides**:
- Comprehensive installation and setup instructions
- Step-by-step execution guide
- Troubleshooting section for common issues
- Description of all outputs and their locations
- Expected runtime and resource requirements

**File Delivered**:
- `README.md`: This comprehensive documentation

---

### 3. Analysis Code (Jupyter Notebook)

**Requirement**: Code for downstream analysis and figure reproduction.

**What You Need to Create** (Not auto-generated by pipeline):

Create a Jupyter notebook (`FinalProjectResultsAndReport.ipynb`) that includes:

**Required Analyses**:

1. **Load and visualize QC metrics**:
   - Read MultiQC report data
   - Create plots of TSS enrichment across samples
   - Report FRiP scores across samples
   - Compare WT vs KO quality metrics

2. **Differential accessibility analysis**:
   - Load differential peaks from `results/differential_peaks/`

3. **Peak annotation visualization**:
   - Load annotation data from `results/differential_annotation/`

4. **Motif enrichment visualization**:
   - Parse HOMER motif results
   - Create plots of top enriched motifs
   - Visualize motif logos
   - Compare motif enrichment between conditions

5. **Figure reproduction** (Figures 6a-6f from publication):
   - Load necessary data files
   - Recreate publication figures
   - Compare your results to original publication

**Pipeline Outputs You'll Use in Your Notebook**:
- `results/multiqc_data/`: QC metrics in machine-readable format
- `results/tss_enrichment/*_summary.txt`: TSS scores per sample
- `results/frip/*_summary.txt`: FRiP scores per sample  
- `results/differential_peaks/WT_vs_KO_differential_peaks.txt`: Differential regions
- `results/differential_annotation/WT_vs_KO_annotated.txt`: Annotated differential peaks
- `results/motifs/WT_vs_KO/knownResults.txt`: Motif enrichment table
---
## Pipeline Design Decisions

### Why Remove Mitochondrial Reads?
Mitochondrial DNA is highly accessible and can comprise 30-80% of ATAC-seq reads, skewing the analysis. Removal is standard practice for ATAC-seq.

### Why Use HOMER for Peak Calling?
HOMER is optimized for transcription factor ChIP-seq and ATAC-seq data, providing better peak calls for accessible chromatin regions compared to MACS2 (which is optimized for histone modifications).

### Single-End vs Paired-End
This dataset uses single-end sequencing. The pipeline is configured accordingly (no fragment size estimation needed).

---

![alt text](image.png)
