#!/bin/bash
#
#SBATCH --partition=short
#SBATCH --job-name=metagenome_profiler
#SBATCH --output=metagenome_profiler.log
#SBATCH --error=metagenome_profiler.log
#SBATCH --ntasks=1
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=10
#SBATCH --mem=120000
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=user@institution.edu

# Make sure conda is visible
source ~/miniconda3/etc/profile.d/conda.sh

# Activate microbiome workbench environment
conda activate metagenome_profiler

# Specify arguments
FASTQ_R1="$1"
FASTQ_R2="$2"
OUT_DIR="$3"
REF="$4"
MAX_MEM=$((SLURM_MEM_PER_NODE * 90 / 100))
CPU="${SLURM_CPUS_PER_TASK:-1}"

# Run metagenome profiler
metagenome_profiler.sh \
  -1 "$FASTQ_R1" \
  -2 "$FASTQ_R2" \
  -o "$OUT_DIR" \
  -r "$REF" \
  -m "$MAX_MEM" \
  -t "$CPU"
