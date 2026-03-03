#!/bin/bash

# Load necessary modules
module load colabfold/1.5.2/gcc

# Arguments
fasta_file="$1"
output_dir="$2"

# Check if arguments are provided
if [ -z "$fasta_file" ] || [ -z "$output_dir" ]; then
  echo "Usage: $0 <fasta_file> <output_dir>"
  exit 1
fi

# Ensure the output directory exists
mkdir -p "$output_dir"

# Set environment variables if needed
export RESULT_FOLDER="$output_dir"

# Use the number of CPUs allocated by SLURM
threads=${SLURM_CPUS_PER_TASK:-4}  # Default to 4 if SLURM_CPUS_PER_TASK is not set

# Run colabfold_search with the correct number of threads
colabfold_search --threads="$threads" --db-load-mode=2 "$fasta_file" "${COLABFOLD_DB}" "$RESULT_FOLDER" --filter 0
