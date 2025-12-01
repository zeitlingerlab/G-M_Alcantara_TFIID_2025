---
Author: Sergio G-M Alcantara and Melanie Weilert
Date: March 2025
Purpose: Give setup directions for TFIID paper
---

# Introduction

Here, we give setup instructions for someone interested in reproducing analysis from our paper addressing TFIID ChIP-nexus. The steps we take are:

1. Process sequencing data (Snakemake)
2. Analysis (Python and R)

Please keep in mind that the Stowers Institute infrastructure relies on an HPC that runs SLURM jobs as well as allows for interactive sessions hosted using both CPUs and GPUs. Because of this, much of the work reported below will be designed under that workflow.

# Step 1: Processing

This is the environment used to align and process genomics data based on the given `Snakefile`. This is part of a container set up by Jonathon Russell from the Stowers Institute to manage the custom Zeitlinger lab pipeline environment requirements.

All experimental samples and reprocessed samples from GEO are listed under: `/l/Zeitlinger/ZeitlingerLab/Manuscripts/TFIID/analysis/1_processing/0_setup/1_define_samples.xlsx`. We ran a `snakemake` pipeline to process all samples. The command was run to allocated SLURM queued jobs using the following script:

```
sbatch code/0_setup/2_process_samples.slurm
```

## Versions

In brief, the versions of key packages are as follows for this environment:

+ python=3.11.5
  + os
  + math
  + itertools
  + csv=1.0
  + numpy=1.24.3
  + pandas=2.0.3
  + openpyxl=3.0.10
+ R=4.2.3
  + optparse_1.7.3
  + testit_0.13
  + parallel_4.2.3
  + dplyr_1.1.2
  + plyranges_1.18.0
  + readxl_1.4.3
  + readr_2.1.4
  + Rsamtools_2.14.0
  + BiocParallel_1.32.6
  + RCurl_1.98-1.12
  + ShortRead_1.56.1
  + GenomicAlignments_1.34.1
  + GenomicRanges_1.50.2
  + magrittr_2.0.3
  + rtracklayer_1.58.0
  + Rcpp_1.0.11
  + stringr_1.5.1
+ ucsc
+ fastx-toolkit=0.0.14
+ cutadapt=4.2
+ macs2=2.2.7.1
+ samtools=1.15.1
+ bowtie2=2.3.5.1
+ zcat=1.9
+ snakemake=7.32.4


### Supplementary software

Other packages are required for processing the pipeline:
+ Java OpenJDK==1.8.0_191
+ PICARD==2.23.8
+ STAR=2.7.1a

### Supplementary data

The following annotations files were used for gene expression analysis:
 + ensGene.v101

# Step 2: Analysis

## Bigwig merging of the replicates

For merging the data, the following shell script was use : 2_analysis/scripts/bwMerge_run.sh
Such as : ./scripts/bwMerge_run.sh ./scripts/bigwigs_merged.txt ../1_processing/bw 4
Data location: From the 1_processing/bw folder, the data are merged using the table in the following text file: 2_analysis/scripts/bigwigs_merged.txt

It uses the bwMerge_script.R within the shell script. The following R packages were used:
+ R-version=4.4.1
+ rtracklayer=1.64.0
+ parallel=4.4.1
+ GenomicRanges=1.56.2
+ plyranges=1.24.0
+ GenomicAlignments=1.40.0
+ data.table=1.16.2


## Data Analysis for figures generation

Upon processing and storage in `code/2_analysis`, data was then modeled and analyzed. Analysis was conducted using R, with R versions reported at the bottom of relevant .Rmds. For R, `sessionInfo()` is reported with relevant packages and versions at the bottom of each rendered markdown file. Markdown files are numbered in the order by which they were run. Raw figures can be found here as well as code and associated scripts to run analysis.

Finally, we used CAGEr (v2.14.0) to map CTSSs from ModENCODE CAGE-seq data (described in Methods).
