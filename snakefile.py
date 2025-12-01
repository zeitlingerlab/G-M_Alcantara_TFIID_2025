"""
Author: Sergio Garcia-Moreno Alcantara
Affiliation: Stowers Institute
Aim: Align CAGE-seq fly embryo data
Date: December 2020
Run: snakemake

Requirements:
------------------
- R >= 3.2.5
- Bioconductor >= 3.2
- bowtie == 1.1.2
- gzcat
- samtools >= 1.3.1

Main target rules:
------------------

- unzip: decompress fastq files for alignment
- fastq_align: align FASTQ reads to the specified genome

"""

#Setup
import csv
import os
from itertools import product

##############################################################################
#Required inputs to run Snakemake...raw FASTQ files should follow {sample}_{rep} naming convention.
##############################################################################

SAMPLES=["Nuclear"] #factors to process
REPS=[1,2] #replicates for each factor
BOWTIE_INDEXES='/n/data1/genomes/indexes/dm6/annotation/Ens_102/STAR_51bp/'

##############################################################################
# Create rule to determine outputs based on FACTOR and REP above.
##############################################################################
rule all:
    input:
       expand("bam/kc167_{sample}_CAGE_{rep}.bam", sample=SAMPLES, rep=REPS),

##############################################################################
# Rules in pipeline are reported below
##############################################################################

# Unzip fastq files for alignment
rule unzip:
    input:
        "fastq/kc167_{sample}_CAGE_{rep}.fastq.gz",
    output:
        "fastq/kc167_{sample}_CAGE_{rep}.fastq",
    shell:
        "zcat {input} > {output}"

# Align CAGE-seq data using STAR
rule fastq_align:
    input:
        "fastq/kc167_{sample}_CAGE_{rep}.fastq",
    output:
        "bam/kc167_{sample}_CAGE_{rep}.bam",
    params:
        indexes = BOWTIE_INDEXES, #indexes are faster versions of .fa files, specific to bowtie1
        nworkers = 10, #numer of parallel processes
        alignments_reported = 1, #how many valid alignments reported
        multialignments_allowed = 1, #suppress all alignments if more than these reportable alignments exist
        mismatches_allowed = 3, #mismatches allowed in alignments
    message:
        "Aligning CAGE-seq sample...",
    shell:
        "STAR --genomeDir {params.indexes} \
        --runThreadN {params.nworkers} \
        --readFilesIn {input} \
        --genomeLoad NoSharedMemory \
        --outFilterMultimapNmax 500 \
        --alignSJoverhangMin 8 \
        --alignSJDBoverhangMin 1 \
        --outFilterMismatchNmax 999 \
        --outFilterMismatchNoverReadLmax 0.04 \
        --alignIntronMin 20 \
        --alignIntronMax 1000000 \
        --outSAMheaderCommentFile COfile.txt \
        --outSAMheaderHD @HD VN:1.4 SO:coordinate \
        --outFilterType BySJout \
        --outSAMattributes NH HI AS NM MD \
        --outFilterScoreMinOverLread 0.85 \
        --outFilterIntronMotifs RemoveNoncanonicalUnannotated \
        --seedSearchStartLmax 30 \
        --outSAMtype BAM SortedByCoordinate \
        --outSAMunmapped Within \
        --outFileNamePrefix {output}"
