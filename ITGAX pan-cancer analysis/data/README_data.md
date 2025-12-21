# Data Access and Notes (README_data.md)

This repository does **not** redistribute raw TCGA/GEO/cBioPortal/HPA data.  
All datasets used in this study are publicly available from their original sources and were accessed in accordance with the corresponding repository policies. The repository provides **R scripts** and **instructions** to reproduce data processing, statistical analysis, and figure generation.

## 1) TCGA data
**Source:** Genomic Data Commons (GDC) / TCGA  
**Data types used:** RNA-seq expression, clinical endpoints (OS/DSS/DFI/PFI), somatic mutation (MAF)  
**Access method:** via R packages (e.g., `TCGAbiolinks`) and/or GDC portal as described in the manuscript.

- RNA-seq expression was processed and normalized (TPM) in R.
- Somatic mutation MAF files were downloaded and used for TMB calculation.

**Where to place data (recommended):**
- Raw downloads (optional / large): `data/raw/`
- Processed matrices used by scripts: `data/processed/`

> Note: Due to size limitations and data policies, raw TCGA files are not stored in this GitHub repository.

## 2) GEO datasets (inflammatory diseases and validation cohorts)
**Source:** NCBI GEO  
**Datasets used (as described in Methods):**
- GSE66360 (AMI)
- GSE55235 (RA)
- GSE100927 (AS)
- GSE75214 (IBD)
- GSE61635 (SLE)
- (If applicable for scRNA-seq visualization) GSE167297, GSE121636

**Access method:** `GEOquery::getGEO()` or GEO website.

**Notes:**
- For cross-platform datasets, analyses focus on **qualitative upregulation trends** as described in Methods.
- Differential expression was performed using `limma`.

## 3) HPA (Human Protein Atlas)
**Source:** Human Protein Atlas (HPA)  
**Data used:** tissue-level protein abundance / expression summaries  
**Access method:** downloaded from HPA website or via exported tables used in analysis scripts.

## 4) cBioPortal
**Source:** cBioPortal  
**Data used:** MSI score (e.g., MSI_SCORE_MANTIS where available) and mutation-related clinical attributes  
**Access method:** `cBioPortalData` R package and/or cBioPortal web portal.

## 5) Immune infiltration tools
This study used established deconvolution / platform outputs (as per Methods), such as:
- xCell
- TIMER / TIMER2.0

If your analysis relied on online platform outputs, place exported result tables into:
- `data/processed/immune/`

## 6) Methylation and drug sensitivity platforms
Some analyses were performed using established web platforms according to their standard pipelines (as described in Methods):
- UALCAN (methylation)
- GSCA (methylation–expression association and drug sensitivity)
- GEPIA2 (clinical stage analysis)
- TISCH2 (single-cell visualization)

Where applicable, exported tables used for plotting can be stored under:
- `data/processed/platform_exports/`

## 7) What is included in this repository
- All R scripts for preprocessing, statistical analysis, and figure generation
- Minimal processed/derived data tables needed for reproducing key plots (where policy allows)
- `session_info.txt` to document the R environment

## 8) What is NOT included
- Raw TCGA mutation MAF files (large)
- Raw GEO CEL/FASTQ files
- Any controlled-access or patient-identifiable data

## 9) Repository link
Code repository: YOUR_GITHUB_REPO_LINK
