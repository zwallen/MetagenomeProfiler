#!/bin/bash

set -euo pipefail

MAX_MEM="$1"
CPU="$2"

# Make sure conda is visible
source ~/miniconda3/etc/profile.d/conda.sh

# Create the conda environment using YAML file
if [[ ! -d ~/miniconda3/envs/metagenome_profiler ]]; then
  conda env create -f metagenome_profiler.yml
fi

# Activate environment
conda activate metagenome_profiler
ENV_PATH=~/miniconda3/envs/metagenome_profiler

# Download genome reference files

REF_PATH="${ENV_PATH}/opt/genome_references"
mkdir -p "$REF_PATH"

## Human genome
wget "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.fna.gz"
gunzip GCF_000001405.40_GRCh38.p14_genomic.fna.gz
mv GCF_000001405.40_GRCh38.p14_genomic.fna "${REF_PATH}/"
HUMAN_REF="${REF_PATH}/GCF_000001405.40_GRCh38.p14_genomic.fna"

## Mouse genome
wget "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/635/GCF_000001635.27_GRCm39/GCF_000001635.27_GRCm39_genomic.fna.gz"
gunzip GCF_000001635.27_GRCm39_genomic.fna.gz
mv GCF_000001635.27_GRCm39_genomic.fna "${REF_PATH}/"
MOUSE_REF="${REF_PATH}/GCF_000001635.27_GRCm39_genomic.fna"

# Index genome reference files with bbmap
bbmap.sh \
  build=1 \
  "ref=${HUMAN_REF}" \
  "path=${REF_PATH}" \
  "t=${CPU}" \
  "-Xmx${MAX_MEM}m"
bbmap.sh \
  build=2 \
  "ref=${MOUSE_REF}" \
  "path=${REF_PATH}" \
  "t=${CPU}" \
  "-Xmx${MAX_MEM}m"

# Download databases for bioinformatic workflows

## MetaPhlAn CHOCOPhlAn SGB databases
metaphlan \
  --install \
  --index mpa_vJan26_CHOCOPhlAnSGB_202611 \
  --nproc "$CPU"

metaphlan \
  --install \
  --index mpa_vOct22_CHOCOPhlAnSGB_202403 \
  --nproc "$CPU"

## HUMAnN databases
mkdir -p "${ENV_PATH}/opt/humann_databases"

humann_databases \
  --download chocophlan full \
  "${ENV_PATH}/opt/humann_databases/"

humann_databases \
  --download uniref uniref90_ec_filtered_diamond \
  "${ENV_PATH}/opt/humann_databases/"

humann_databases \
  --download utility_mapping full \
  "${ENV_PATH}/opt/humann_databases/"

# Peform miscellaneous modifications to HUMAnN scripts

## Edit config script so we do not get MetaPhlAn version error
sed -i 's/"line" : -1/"line" : 0/' \
  "${ENV_PATH}/lib/python3.12/site-packages/humann/config.py"

## Edit prescreen script to update bowtie2out to mapout
sed -i 's/--bowtie2out/--mapout/' \
  "${ENV_PATH}/lib/python3.12/site-packages/humann/search/prescreen.py"

## Edit MinPath script to avoid python syntax error
sed -i "s/m = re.match('/m = re.match(r'/" \
  "${ENV_PATH}/lib/python3.12/site-packages/humann/quantify/MinPath12hmp.py"

# Copy over pipeline script and sbatch launcher script to environment bin
install -m 755 metagenome_profiler.sh "${ENV_PATH}/bin/"
install -m 755 process_metagenome_dataset.sh "${ENV_PATH}/bin/"

echo " "
echo "*** Metagenome profiler environment setup has completed ***"
echo " "