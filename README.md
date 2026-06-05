# Bulk RNA-Seq Analysis Pipeline

## Overview

This repository contains a complete end-to-end **Bulk RNA-Seq analysis workflow** for human transcriptome studies. The pipeline performs:

1. Raw read quality assessment
2. Adapter and quality trimming
3. Genome alignment using HISAT2
4. BAM processing and alignment statistics
5. Gene quantification using FeatureCounts
6. MultiQC report generation
7. Differential gene expression analysis using edgeR
8. Functional enrichment analysis (KEGG, GO, GSEA)
9. Publication-quality visualization

The workflow is divided into three major scripts:

| File           | Purpose                                      |
| -------------- | -------------------------------------------- |
| `config.sh`    | Pipeline configuration and reference setup   |
| `RNA-Seq.sh`   | Primary RNA-Seq processing pipeline          |
| `Downstream.R` | Differential expression and pathway analysis |

---

# Pipeline Workflow

```text
Raw FASTQ
    │
    ▼
FastQC
    │
    ▼
Trimmomatic
    │
    ▼
FastQC (Trimmed Reads)
    │
    ▼
HISAT2 Alignment
    │
    ▼
SAMtools Sorting & Indexing
    │
    ▼
FeatureCounts
    │
    ▼
Gene Count Matrix
    │
    ▼
edgeR Differential Expression
    │
    ├── Volcano Plot
    ├── PCA
    ├── Heatmap
    │
    ▼
Functional Enrichment
    ├── KEGG
    ├── GO Biological Process
    ├── GO Molecular Function
    └── GSEA
```

---

# Software Requirements

## RNA-Seq Processing

* FastQC
* Trimmomatic
* HISAT2
* SAMtools
* FeatureCounts (Subread)
* MultiQC

## R Packages

```r
library(edgeR)
library(dplyr)
library(ggplot2)
library(pheatmap)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(matrixStats)
library(ggrepel)

library(clusterProfiler)
library(msigdbr)
```

---

# Project Structure

```text
Project1/
│
├── Project1_samplesheet.csv
│
├── Result/
│   ├── fastqc/
│   ├── trimmomatic/
│   ├── hisat2/
│   ├── samtools/
│   ├── featurecounts/
│   ├── multiqc_report/
│   ├── star/
│   └── starfusion/
│
├── RNA-Seq.sh
├── config.sh
└── Downstream.R
```

---

# Input Files

## Sample Sheet

Create a CSV file:

```csv
sample_id,read1,read2
Sample1,/path/sample1_R1.fastq.gz,/path/sample1_R2.fastq.gz
Sample2,/path/sample2_R1.fastq.gz,/path/sample2_R2.fastq.gz
```

## Metadata File

Required for differential expression analysis.

```csv
sample_id,group,condition
C1,Control,TreatmentA
C2,Control,TreatmentA
T1,Tumor,TreatmentB
T2,Tumor,TreatmentB
```

---

# Configuration

Edit `config.sh` before running.

## Reference Files

```bash
genome_fa=/path/GRCh38.primary_assembly.genome.fa
gtf_file=/path/gencode.annotation.gtf
```

## Project Settings

```bash
project_name="Project1"
base_dir="/path/project"
threads=32
```

---

# Running the RNA-Seq Pipeline

```bash
chmod +x RNA-Seq.sh
./RNA-Seq.sh
```

The pipeline automatically performs:

### 1. FastQC

Quality assessment of raw sequencing reads.

### 2. Trimmomatic

Adapter removal and quality trimming.

### 3. FastQC (Post-trimming)

Validation of trimmed reads.

### 4. HISAT2 Alignment

Reads are aligned against the GRCh38 reference genome.

### 5. SAMtools

* BAM conversion
* Sorting
* Indexing
* Alignment statistics

### 6. FeatureCounts

Gene-level read counting using GENCODE annotation.

### 7. Gene Biotype Summary

Summarizes expression by gene biotype.

### 8. MultiQC

Aggregates all QC reports into a single report.

---

# Differential Expression Analysis

Run:

```bash
Rscript Downstream.R
```

The script performs:

## Data Preparation

* Load count matrix
* Load metadata
* Ensembl ID cleanup
* Ensembl → Gene Symbol conversion

## edgeR Analysis

* Low-expression filtering
* TMM normalization
* Dispersion estimation
* Quasi-likelihood testing

DEGs are classified as:

| Category      | Criteria                      |
| ------------- | ----------------------------- |
| Upregulated   | logFC > 1 and P-value < 0.01  |
| Downregulated | logFC < -1 and P-value < 0.01 |

---

# Generated Visualizations

## Volcano Plot

Shows significant upregulated and downregulated genes.

## PCA Plot

Sample clustering and batch assessment.

## Heatmap

Top variable genes across samples.

---

# Functional Enrichment Analysis

The pipeline automatically performs:

## KEGG Pathway Enrichment

Outputs:

```text
*_KEGG.csv
*_KEGG.png
```

## Gene Ontology

### Biological Process (BP)

```text
*_GO_BP.csv
*_GO_BP.png
```

### Molecular Function (MF)

```text
*_GO_MF.csv
*_GO_MF.png
```

## Gene Set Enrichment Analysis (GSEA)

MSigDB collections:

* Hallmark (H)
* GO Biological Process (BP)
* GO Molecular Function (MF)

Outputs:

```text
*_GSEA_H.csv
*_GSEA_H.png

*_GSEA_BP.csv
*_GSEA_BP.png

*_GSEA_MF.csv
*_GSEA_MF.png
```

---

# Output Directory Structure

```text
Result/
│
├── fastqc/
├── trimmomatic/
├── hisat2/
├── samtools/
├── featurecounts/
├── multiqc_report/
│
├── Control_edgeR/
│   ├── normalized_CPM.csv
│   ├── logCPM.csv
│   ├── volcano.png
│   ├── PCA.png
│   └── heatmap.png
│
└── Pathway/
    ├── Control/
    │   ├── KEGG.csv
    │   ├── GO_BP.csv
    │   ├── GO_MF.csv
    │   ├── GSEA_H.csv
    │   ├── GSEA_BP.csv
    │   └── GSEA_MF.csv
```

---

# Supported Species

Current implementation is configured for:

* Homo sapiens (GRCh38)
* GENCODE annotation

To use other organisms, update:

* Reference genome
* Annotation GTF
* Annotation database package in R

Examples:

```r
org.Mm.eg.db   # Mouse
org.Rn.eg.db   # Rat
```

---

# Citation

If you use this workflow in your research, please cite:

* edgeR
* HISAT2
* FeatureCounts
* clusterProfiler
* MSigDB
* GENCODE

---

# Author

**SubhashreeTech**

Bioinformatics | RNA-Seq | Transcriptomics | Functional Genomics
