# Author : Simon Bourdareau
# Date : March 2025
# Institution : Stowers Institute for Medical Research

# This is the shell script for merged bigwigs generation. Please refer to bwMerge_script.R for the code.

# Remember this script runs originally on the Stowers' HPC with the specific packages listed in the README.md. Those packages need to be install to run this script properly.

# This script is designed to run at the location : 2_analysis/

#!/bin/bash

# Check if the arguments are provided
if [ -z "$1" ] || [ -z "$2" ] || [ -z "$3" ]; then
  echo "Usage: $0 <table_txt_file> <original_files_directory> <max_jobs>"
  exit 1
fi

if [ ! -d "$2" ]; then
  echo "Error: Original files directory '$2' does not exist"
  exit 1
fi

if [ ! -f "$1" ]; then
  echo "Error: Table file '$1' does not exist"
  exit 1
fi

# On cerebro, module load R
# Run this on a interactive session with 40 cpus (4 jobs * 10 workers per job) : sinteractive -c 40 -m 200GB
ml R

# Get the directory where the script is located
SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )"

table_txt_file=$1
original_files_directory=$2

max_jobs=$3  # Set max parallel jobs
declare -A running_jobs
job_count=0

#Make merge_bamfiles directory
finaldir=merge_retest # fullpath : final_directory/2_analysis/$finaldir
mkdir -p $finaldir

finalListMerged=$(cat $table_txt_file | cut -f 1 -d ";" | uniq)

for currentSample in $finalListMerged; do

  echo "$(date) - Processing sample $currentSample"

  listSamplesToMerge=$(awk -F ';' "\$1 ~ \"$currentSample\" {print \$2}" $table_txt_file)
  listSamplesToMerge=$(echo "$listSamplesToMerge" | sed "s|^|${original_files_directory}/|")
  listSamplesToMerge=$(printf "%s," $(echo "$listSamplesToMerge") | sed 's/,$//')

  #No extension
  #No fix needed
  Rscript "$SCRIPT_DIR/bwMerge_script.R" --files $listSamplesToMerge --normalization "rpm" --stranded --flip --fix "start"\
  --genome "BSgenome.Dmelanogaster.UCSC.dm6" --output_path $finaldir --output_prefix_file $currentSample --numworkers 10 &

  pid=$!
  running_jobs["$pid"]="$currentSample"
  ((job_count++))


  while [[ $job_count -ge $max_jobs ]]; do
    wait -n
    for pid in "${!running_jobs[@]}"; do
      if ! kill -0 "$pid" 2>/dev/null; then
        echo "$(date) - Completed ${running_jobs[$pid]} (PID $pid)"
        unset "running_jobs[$pid]"
        ((job_count--))
        break
      fi
    done
  done
done


wait
echo "$(date) - All jobs completed"
