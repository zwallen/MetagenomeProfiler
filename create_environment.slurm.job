#!/bin/bash
#
#SBATCH --partition=short
#SBATCH --job-name=create_environment
#SBATCH --output=create_environment.log
#SBATCH --ntasks=1
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=10
#SBATCH --mem=32000
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=user@institution.edu

MAX_MEM=$((SLURM_MEM_PER_NODE * 90 / 100))
CPU="${SLURM_CPUS_PER_TASK:-1}"

bash create_environment.sh "$MAX_MEM" "$CPU"
