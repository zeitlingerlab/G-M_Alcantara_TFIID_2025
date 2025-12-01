#!/bin/bash
#SBATCH --job-name=process_data
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=10gb
#SBATCH --time=120:00:00
#SBATCH --output=slurm_%j.log
source ~/.bashrc
module load zeitlinger STAR/2.7.1a
ulimit -n 100000
cd /l/Zeitlinger/ZeitlingerLab/Manuscripts/TFIID/analysis/1_processing
snakemake --latency-wait 120 --profile slurm --resources disk_mb=500000
