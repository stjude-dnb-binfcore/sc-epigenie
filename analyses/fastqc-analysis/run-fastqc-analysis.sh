#!/bin/bash

set -e
set -o pipefail

# Parallel FastQC: MAX_PARALLEL jobs × FASTQC_THREADS threads each (defaults: 6 jobs, 1 threads each)
# Match cores to threads (LSF script vs run-fastqc-analysis.sh):
# `#BSUB -n 6` vs `MAX_PARALLEL=6 FASTQC_THREADS=1`
MAX_PARALLEL="${MAX_PARALLEL:-6}"
FASTQC_THREADS="${FASTQC_THREADS:-1}"

# Default: QC R1 and R3 (10x ATAC). Set RUN_R2_FASTQC=1 to also QC R2 (alternate Cell Ranger input layout).
RUN_R2_FASTQC="${RUN_R2_FASTQC:-0}"

# set up running directory
cd "$(dirname "${BASH_SOURCE[0]}")"

# Read root path
rootdir=$(realpath "./../..")
echo "$rootdir"

########################################################################
# Read metadata_dir from YAML configuration file
metadata_dir=$(cat ${rootdir}/project_parameters.Config.yaml | grep 'metadata_dir:' | awk '{print $2}')
metadata_dir=${metadata_dir//\"/}  # Removes all double quotes
echo "Metadata directory: $metadata_dir"  # Output the directory path

metadata_file=$(cat ${rootdir}/project_parameters.Config.yaml | grep 'metadata_file:' | awk '{print $2}')
metadata_file=${metadata_file//\"/}  # Removes all double quotes
echo "Metadata file: $metadata_file" # Output the file name

# Define the path to the metadata file (adjust to your actual file)
metadata_file="$metadata_dir/$metadata_file"

# Check if metadata file exists
if [ ! -f "$metadata_file" ]; then
  echo "Error: Metadata file '$metadata_file' does not exist."
  exit 1
fi

########################################################################
# Helpers 
run_one_fastqc() {
  local file="$1"
  fastqc -o results/01-fastqc-reports "$file" --threads "$FASTQC_THREADS"
}

wait_for_slot() {
  while (( $(jobs -rp | wc -l) >= MAX_PARALLEL )); do
    if ! wait -n 2>/dev/null; then
      sleep 1
    fi
  done
}

queue_fastqc_for_glob() {
  local clean_path="$1" glob_pattern="$2"

  for file in "$clean_path"/$glob_pattern; do
    [[ -e "$file" ]] || continue
    echo "  Queuing FastQC on: $file"
    wait_for_slot
    run_one_fastqc "$file" &
  done
}

########################################################################################################
# Define the column name for FASTQ - this is by default as defined in the `project_metadata.tsv` file
fastq_column_name="FASTQ"

# Extract the column number of FASTQ from the header (first line)
column_number=$(head -n 1 "$metadata_file" | tr '\t' '\n' | grep -n "^$fastq_column_name$" | cut -d: -f1)

# Check if the FASTQ column exists
if [ -z "$column_number" ]; then
  echo "Error: Column '$fastq_column_name' not found in the metadata file."
  exit 1
fi

########################################################################################################
# Declare an array to store the FASTQ values (unique paths; legacy deduplication)
declare -a fastqc_dir

# Use awk to extract the FASTQ column values (skip the header).
# Comma-separated replicate paths in one row are split and deduplicated like unique dirs.
while IFS= read -r fastq_value; do
  IFS=',' read -ra paths <<< "$fastq_value"
  for raw_path in "${paths[@]}"; do
    clean_path=$(echo "$raw_path" | tr -d '\r' | sed 's/^["'\'']//; s/["'\'']$//')
    [[ -n "$clean_path" ]] || continue
    if [[ ! "${fastqc_dir[@]}" =~ "$clean_path" ]]; then
      fastqc_dir+=("$clean_path")
    fi
  done
done < <(awk -F'\t' -v col="$column_number" 'NR > 1 {print $col}' "$metadata_file")

# Check if the array has values
if [ "${#fastqc_dir[@]}" -gt 0 ]; then
  echo "fastqc_dir is an array with ${#fastqc_dir[@]} elements."
else
  echo "fastqc_dir is empty or failed to extract values."
fi

# Optionally print the FASTQ values for verification
echo "FASTQ values extracted:"
for dir in "${fastqc_dir[@]}"; do
  echo "$dir"
done

echo "FastQC parallelism: ${MAX_PARALLEL} jobs, ${FASTQC_THREADS} threads each"
echo "Read layout: R1 + R3 (RUN_R2_FASTQC=${RUN_R2_FASTQC})"

########################################################################
# Create results dir
mkdir -p results
mkdir -p results/01-fastqc-reports

################################################################################################################
###### STEP 1 ###### ###### ###### ###### ###### ###### ###### ###### ###### ###### ###### ###### ###### ######
################################################################################################################
# Run FastQC per unique FASTQ directory (same logic as legacy script; parallel across files)

# Loop through the array and echo each element
for dir in $(echo "${fastqc_dir[@]}" | tr ' ' '\n' | sort); do
  echo "Processing directory: ${dir}"
  queue_fastqc_for_glob "$dir" '*R1*.fastq.gz'
  if [[ "$RUN_R2_FASTQC" == "1" ]]; then
    queue_fastqc_for_glob "$dir" '*R2*.fastq.gz'
  fi
  queue_fastqc_for_glob "$dir" '*R3*.fastq.gz'
done

wait

################################################################################################################
###### STEP 2 ###### ###### ###### ###### ###### ###### ###### ###### ###### ###### ###### ###### ###### ######
################################################################################################################
# Run multiqc for all samples in the `results` dir to summarize results

cd results/01-fastqc-reports

echo "Checking for previous MultiQC outputs..."
[ -d ../02-multiqc-reports ] && echo "Found existing '../02-multiqc-reports' → removing" && rm -rf ../02-multiqc-reports || echo "No existing '../02-multiqc-reports'"

[ -f ../multiqc_report.html ] && echo "Found existing '../multiqc_report.html' → removing" && rm -f ../multiqc_report.html || echo "No existing '../multiqc_report.html'"


echo "Running MultiQC..."
multiqc .

# Rename folder
mv multiqc_data 02-multiqc-reports

# Move the files related to multiqc in the main `results` dir
mv 02-multiqc-reports ../
mv multiqc_report.html ../

echo "Complete: MultiQC finished successfully."

################################################################################################################
###### THE END ###### ###### ###### ###### ###### ###### ###### ###### ###### ###### ###### ###### ###### ######
################################################################################################################
