#!/bin/bash

set -euo pipefail

##### ARGUMENT PARSING #####

# Set usage message
usage() {
cat <<'EOF'

Usage:
  process_metagenome_dataset.sh \
    -i /path/to/fastq_file_directory \
    -o /path/to/output_directory \
    -r {human|mouse} \
    [options]

Required:
  -i  Directory containing paired-end fastq files.
  -o  Parent directory for pipeline output.
  -r  Host reference genome to use: human or mouse.

Options:
  -s  Path to metagenome_profiler.slurm.job. Default: Expects that the 
      metagenome_profiler.slurm.job in the same directory as this script.
  -h  Show this help message

Expected file naming:
  Each forward read filename must contain "_R1" and its mate must have the same
  file name except with "_R2".

Examples:
  sample_R1.fastq.gz      sample_R2.fastq.gz
  sample_R1_001.fastq.gz  sample_R2_001.fastq.gz

EOF
}

# Initialize variables
IN_DIR=""
OUT_DIR=""
REF=""
SLURM_SCRIPT=""

# Parse arguments
while getopts ":hi:o:r:s:" opt; do
  case "$opt" in
    h) usage; exit 0 ;;
    i) IN_DIR="${OPTARG%/}" ;;
    o) OUT_DIR="${OPTARG%/}" ;;
    r) REF="$OPTARG" ;;
    s) SLURM_SCRIPT="$OPTARG" ;;
    \?) echo "ERROR: Invalid option: -$OPTARG"; exit 1 ;;
    :)  echo "ERROR: Option -$OPTARG requires an argument"; exit 1 ;;
  esac
done

##### CHECK ARGUMENTS #####

# Input and output

## Make sure required arguments are specified
if [[ -z "$IN_DIR" || -z "$OUT_DIR" || -z "$REF" ]]; then
  echo "ERROR: -i, -o, and -r are required"
  exit 1
fi

## Check input directory exists
if [[ ! -d "$IN_DIR" ]]; then
  echo "ERROR: Input directory does not exist"
  exit 1
fi

## Create output directory if not existing already
mkdir -p "$OUT_DIR"

# Reference genome

## Check if reference genome is a correct option
if [[ "$REF" != "human" && "$REF" != "mouse" ]]; then
  echo "ERROR: -r must be either 'human' or 'mouse'"
  exit 1
fi

# SLURM script

## Set SLURM script default location if not provided
if [[ -z "$SLURM_SCRIPT" ]]; then
  SCRIPT_DIR="$(pwd)"
  SLURM_SCRIPT="${SCRIPT_DIR}/metagenome_profiler.slurm.job"
fi

## Check to make sure SLURM script can be found
if [[ ! -f "$SLURM_SCRIPT" ]]; then
  echo "ERROR: SLURM launcher script not found at following location:"
  echo "$SLURM_SCRIPT"
  exit 1
fi

##### INPUT DIRECTORY PARSING #####

# Discover forward (R1) and reverse (R2) files 
shopt -s nullglob
R1_FILES=(
  "$IN_DIR"/*_R1*.fastq.gz
  "$IN_DIR"/*_R1*.fq.gz
  "$IN_DIR"/*_R1*.fastq
  "$IN_DIR"/*_R1*.fq
)
R2_FILES=(
  "$IN_DIR"/*_R2*.fastq.gz
  "$IN_DIR"/*_R2*.fq.gz
  "$IN_DIR"/*_R2*.fastq
  "$IN_DIR"/*_R2*.fq
)
shopt -u nullglob

# Validate fastq files
ERRORS=0

## Check forward read files were found
if (( ${#R1_FILES[@]} == 0 )); then
  echo "ERROR: No files containing '_R1' were found in the input directory"
  ERRORS=1
fi

## Check reverse read files were found
if (( ${#R2_FILES[@]} == 0 )); then
  echo "ERROR: No files containing '_R2' were found in the input directory"
  ERRORS=1
fi

## Check file numbers are the same for forward and reverse reads
if (( ${#R1_FILES[@]} != ${#R2_FILES[@]} )); then
  echo "ERROR: Number of forward and reverse fastq files are not the same"
  ERRORS=1
fi

## Validate R1/R2 pairs
for r1 in "${R1_FILES[@]}"; do
  r2="${r1/_R1/_R2}"
  if [[ ! -f "$r2" ]]; then
    echo "ERROR: Missing R2 mate for: $r1" >&2
    echo "       Expected: $r2" >&2
    ERRORS=1
  fi
done

# If any errors were found, end processing
if (( ERRORS != 0 )); then
  echo "ERROR: Pair validation failed. No jobs were submitted."
  exit 1
fi

# Give summary of file parsing
echo " "
echo "*** Input directory:  $IN_DIR"
echo "*** Output directory: $OUT_DIR"
echo "*** Host reference:   $REF"
echo "*** SLURM launcher:   $SLURM_SCRIPT"
echo " "
echo "*** Found ${#R1_FILES[@]} paired-end sample(s)."
echo " "

##### JOB SUBMISSIONS #####

# Submit job for each file pair
SUBMITTED=0
for r1 in "${R1_FILES[@]}"; do
  # Re-generate R2 file name
  r2="${r1/_R1/_R2}"
  
  # Capture base file name
  sample="$(basename "$r1")"
  sample="${sample%%_R1*}"

  # Perform sbatch submission
  submission="$(
    sbatch \
      --job-name="$sample" \
      "$SLURM_SCRIPT" \
      "$r1" \
      "$r2" \
      "$OUT_DIR" \
      "$REF"
  )"

  echo "$sample: $submission"
  ((SUBMITTED += 1))
  sleep 1
done

echo " "
echo "Submitted $SUBMITTED sample job(s)."
echo " "
