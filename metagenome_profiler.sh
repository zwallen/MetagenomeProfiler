#!/bin/bash

set -euo pipefail

##############################################################
# Whole Genome Shotgun Metagenomic Processing Pipeline       #
# Last updated: 30 Nov 2026                                  #
#                                                            #
# Description: This pipeline wraps various programs to       #
# process raw paired-end whole genome shotgun metagenomic    #
# sequences. The end product of this pipeline are taxonomic  #
# and functional (gene and pathway) profiles that are ready  #
# for further statistical analyses.                          #
##############################################################

echo " "
echo "**************************************************************"
echo "*** Whole Genome Shotgun Metagenomic Processing Pipeline   ***"
echo "*** Last updated: 30 Nov 2026                              ***"
echo "**************************************************************"
echo " "
echo "*** $(date) ***"
echo " "

##### ARGUMENT PARSING #####

# Initialize variables
FASTQ1=""
FASTQ2=""
OUT_DIR=""
REF=""
MAX_MEM=""
CPU=""

# Parse arguments
while getopts ":h1:2:o:r:m:t:" opt; do
  case $opt in
    h)
    echo " Parameters:                                                "
    echo "     -h    Print the parameter list below then exit.        "
    echo "                                                            "
    echo " Required analysis parameters                               "
    echo "     -1    Path to fastq file for the forward (R1) reads.   "
    echo "     -2    Path to fastq file for the reverse (R2) reads.   "
    echo "     -o    Directory to put output of pipeline.             "
    echo "     -r    (Optional) Host reference genome to use, either  "
    echo "           'human' or 'mouse'. Default is to use human.     "
    echo "     -m    (Optional) Max memory in MB to use when running  "
    echo "           pipeline steps. Will be calculated from available"
    echo "           memory if not provided.                          "
    echo "     -t    (Optional) Number of threads (CPUs) to use for   "
    echo "           programs that allow parallelization. Will be     "
    echo "           calculated from available threads/cores if not   "
    echo "           provided.                                        "
    exit 0 ;;
    1) FASTQ1="$OPTARG" ;;
    2) FASTQ2="$OPTARG" ;;
    o) OUT_DIR="${OPTARG%/}" ;;
    r) REF="$OPTARG" ;;
    m) MAX_MEM="$OPTARG" ;;
    t) CPU="$OPTARG" ;;
    \?) echo "Invalid option: $OPTARG" 1>&2; exit 1 ;;
    :) echo "Invalid option: $OPTARG requires an argument" 1>&2; exit 1 ;;
  esac
done

##### CHECK ARGUMENTS #####

# Input data

## Check both forward and reverse reads are specified
if [[ -z "$FASTQ1" ]] || [[ -z "$FASTQ2" ]]; then
  echo "ERROR: Arguments -1 and -2 are required"
  exit 1
fi

## Check forward reads contain "_R1" and reverse contains "_R2"
if [[ "$FASTQ1" != *"_R1"* || "$FASTQ2" != *"_R2"* ]]; then
  echo "ERROR: Sequences in input directory expected to be paired-end Illumina"
  echo "fastq files whose file names contain the strings '_R1' and '_R2'"
  exit 1
fi

# Output directory

## Check output directory was given
if [[ -z "$OUT_DIR" ]]; then
  echo "ERROR: Argument -o is required, supply an output directory"
  exit 1
fi

## Create output directory if not existing already
mkdir -p "$OUT_DIR"

# Reference genome

## If reference type specified, check its a correct option
if [[ ! -z "$REF" ]]; then
  if [[ "$REF" != "human" ]] && [[ "$REF" != "mouse" ]]; then
    echo "ERROR: Argument -r should be either 'human' or 'mouse'"
    exit 1
  fi
fi

# Max memory

## If memory not given, calculate it from 80% of free memory
if [[ -z "$MAX_MEM" ]]; then
  MAX_MEM=$(free -m | awk '/^Mem:/ {printf "%d", $7 * 0.8}')
fi

## Check memory is a positive integer
if [[ ! "$MAX_MEM" =~ ^[0-9]+$ ]] || (( MAX_MEM <= 0 )); then
  echo "ERROR: Argument -m should be a positive integer"
  exit 1
fi

# Number of threads (CPUs)

## If threads/CPUs not given, calculate it using nproc
if [[ -z "$CPU" ]]; then
  CPU=$(nproc)
fi

## Check threads/CPUs is a positive integer
if [[ ! "$CPU" =~ ^[0-9]+$ ]] || (( CPU <= 0 )); then
  echo "ERROR: Argument -t should be a positive integer"
  exit 1
fi

# Start run time capture
SECONDS=0

##### SET REFERENCE GENOMES AND DATABASES #####

# Set latest genome reference files and databases
latest_human=GCF_000001405.40_GRCh38.p14_genomic.fna
latest_mouse=GCF_000001635.27_GRCm39_genomic.fna
latest_metaphlan_db=mpa_vJan26_CHOCOPhlAnSGB_202605
latest_humann_db=mpa_vOct22_CHOCOPhlAnSGB_202403

# If reference type is empty, set as "human"
if [[ -z "$REF" ]]; then
  REF="human"
fi

# Set genome reference file path and bbmap build
REF_PATH=~/miniconda3/envs/metagenome_profiler/opt/genome_references
if [[ "$REF" == "human" ]]; then
  REF_FILE="${REF_PATH}/${latest_human}"
  REF_BUILD=1
fi
if [[ "$REF" == "mouse" ]]; then
  REF_FILE="${REF_PATH}/${latest_mouse}"
  REF_BUILD=2
fi

# Set HUMAnN database paths
DB_PATH=~/miniconda3/envs/metagenome_profiler/opt/humann_databases
CHOCO="${DB_PATH}/chocophlan"
UNIREF="${DB_PATH}/uniref"

echo " "
echo "*** Host reference: ${REF_FILE##*/} ***"
echo "*** MetaPhlAn taxonomic database: ${latest_metaphlan_db} ***"
echo "*** HUMAnN taxonomic database: ${latest_humann_db} ***"
echo " "

##### CREATE DIRECTORY FOR PIPELINE OUTPUT #####

# Extract base file name from forward read file
FILE_NAME="${FASTQ1##*/}"
FILE_NAME="${FILE_NAME%%_R1*}"

# Set and create results directory
RESULTS_DIR="${OUT_DIR}/${FILE_NAME}"
mkdir -p "$RESULTS_DIR"

echo " "
echo "*** Directory for output: ${RESULTS_DIR} ***"
echo " "

##### INITIAL FASTQC REPORT #####

echo " "
echo "*** Running FastQC on input fastq files ***"
echo " "

# Set and create sub-directory for output
SUB_OUT_DIR="${RESULTS_DIR}/1.FastQC_Initial_Reports"
mkdir -p "$SUB_OUT_DIR"

# Run FastQC
fastqc \
  "$FASTQ1" \
  "$FASTQ2" \
  -d "$SUB_OUT_DIR" \
  --outdir "$SUB_OUT_DIR"

echo " "
echo "*** Initial FastQC reports complete ***"
echo " "

##### QC AND LOW-COMPLEXITY SEQUENCE FILTERING #####

echo " "
echo "*** Performing QC and low-complexity sequence filtering ***"
echo " "

# Set and create sub-directories for output
SUB_OUT_DIR="${RESULTS_DIR}/2.Quality_Controlled_Sequences"
mkdir -p "$SUB_OUT_DIR"
mkdir -p "${SUB_OUT_DIR}/Filtered_Sequences"

# Run BBDuk
bbduk.sh \
  "in=${FASTQ1}" \
  "in2=${FASTQ2}" \
  "out=${SUB_OUT_DIR}/${FILE_NAME}_R1.fastq.gz" \
  "out2=${SUB_OUT_DIR}/${FILE_NAME}_R2.fastq.gz" \
  "outm=${SUB_OUT_DIR}/Filtered_Sequences/${FILE_NAME}_R1.fastq.gz" \
  "outm2=${SUB_OUT_DIR}/Filtered_Sequences/${FILE_NAME}_R2.fastq.gz" \
  "stats=${SUB_OUT_DIR}/${FILE_NAME}_stats.txt" \
  ftm=5 tpe tbo qtrim=rl trimq=25 minlen=50 ref=adapters,phix \
  entropy=0.5 entropywindow=50 entropyk=5 \
  "t=${CPU}" \
  "-Xmx${MAX_MEM}m"

# Set quality controlled fastq file paths
QC_FASTQ1="${SUB_OUT_DIR}/${FILE_NAME}_R1.fastq.gz"
QC_FASTQ2="${SUB_OUT_DIR}/${FILE_NAME}_R2.fastq.gz"

echo " "
echo "*** QC and low-complexity sequence filtering complete ***"
echo " "

##### REMOVAL OF HOST SEQUENCES #####

echo " "
echo "*** Performing removal of contaminant host sequences ***"
echo " "

# Set and create sub-directories for output
SUB_OUT_DIR="${RESULTS_DIR}/3.Decontaminated_Sequences"
mkdir -p "$SUB_OUT_DIR"
mkdir -p "${SUB_OUT_DIR}/Filtered_Sequences"

# Run BBMap
bbmap.sh \
  "in1=${QC_FASTQ1}" \
  "in2=${QC_FASTQ2}" \
  "outu1=${SUB_OUT_DIR}/${FILE_NAME}_R1.fastq.gz" \
  "outu2=${SUB_OUT_DIR}/${FILE_NAME}_R2.fastq.gz" \
  "outm1=${SUB_OUT_DIR}/Filtered_Sequences/${FILE_NAME}_${REF}_R1.fastq.gz" \
  "outm2=${SUB_OUT_DIR}/Filtered_Sequences/${FILE_NAME}_${REF}_R2.fastq.gz" \
  "statsfile=${SUB_OUT_DIR}/${FILE_NAME}_stats.txt" \
  "path=${REF_PATH}" \
  "build=${REF_BUILD}" \
  "t=${CPU}" \
  "-Xmx${MAX_MEM}m"

# Set decontaminated fastq file paths
QC_DECONTAM_FASTQ1="${SUB_OUT_DIR}/${FILE_NAME}_R1.fastq.gz"
QC_DECONTAM_FASTQ2="${SUB_OUT_DIR}/${FILE_NAME}_R2.fastq.gz"

echo " "
echo "*** Removal of contaminant host sequences complete ***"
echo " "

##### FINAL FASTQC REPORT #####

echo " "
echo "*** Running final FastQC on processed fastq files ***"
echo " "

# Set and create sub-directory for output
SUB_OUT_DIR="${RESULTS_DIR}/4.FastQC_Final_Reports"
mkdir -p "$SUB_OUT_DIR"

# Run FastQC
fastqc \
  "$QC_DECONTAM_FASTQ1" \
  "$QC_DECONTAM_FASTQ2" \
  -d "$SUB_OUT_DIR" \
  --outdir "$SUB_OUT_DIR"

echo " "
echo "*** Final FastQC reports complete ***"
echo " "

##### TAXONOMIC PROFILING #####

echo " "
echo "*** Performing MetaPhlAn taxonomic profiling ***"
echo " "

# Set and create sub-directory for output
SUB_OUT_DIR="${RESULTS_DIR}/5.Taxonomic_Profiling"
mkdir -p "$SUB_OUT_DIR"

# Remove mapping file if it exists from a previous run
if [[ -f "${SUB_OUT_DIR}/${FILE_NAME}.bowtie2.bz2" ]]; then
  rm "${SUB_OUT_DIR}/${FILE_NAME}.bowtie2.bz2"
fi

echo " "
echo "*** Calculating taxonomic relative abundances (w/o unclassified) ***"
echo " "

# Run MetaPhlAn to calculate relative abundances w/o unclassified estimation
metaphlan \
  "${QC_DECONTAM_FASTQ1},${QC_DECONTAM_FASTQ2}" \
  --input_type fastq \
  --index "$latest_metaphlan_db" \
  --mapout "${SUB_OUT_DIR}/${FILE_NAME}.bowtie2.bz2" \
  --output_file "${SUB_OUT_DIR}/${FILE_NAME}_metaphlan_rel_ab.tsv" \
  --skip_unclassified_estimation \
  --nproc "$CPU" \
  --verbose

echo " "
echo "*** Calculating taxonomic relative abundances (w/ unclassified) ***"
echo " "

# Run MetaPhlAn to calculate relative abundances w/ unclassified estimation
metaphlan \
  "${SUB_OUT_DIR}/${FILE_NAME}.bowtie2.bz2" \
  --input_type mapout \
  --index "$latest_metaphlan_db" \
  --output_file "${SUB_OUT_DIR}/${FILE_NAME}_metaphlan_rel_ab_w_unknown.tsv" \
  --nproc "$CPU" \
  --verbose

# Extract number of total reads processed
NREADS=$(
  bzcat "${SUB_OUT_DIR}/${FILE_NAME}.bowtie2.bz2" | \
  grep '#nreads' | \
  awk '{print $2}'
)

# Calculate count data by multiplying relative abundances and total number of reads 
awk \
  -v nreads="$NREADS" \
  'BEGIN{OFS="\t"}
    /^#/ {sub(/additional_species/, "counts\tadditional_species"); print; next}
    {printf "%s\t%s\t%s\t%.0f\t%s\n", $1,$2,$3,($3/100)*nreads,$4}
  ' "${SUB_OUT_DIR}/${FILE_NAME}_metaphlan_rel_ab_w_unknown.tsv" \
  > "${SUB_OUT_DIR}/${FILE_NAME}_metaphlan_rel_ab_w_counts.tsv"

echo " "
echo "*** Taxonomic profiling complete ***"
echo " "

##### FUNCTIONAL PROFILING #####

echo " "
echo "*** Performing HUMAnN functional profiling ***"
echo " "

# Set and create sub-directory for output
SUB_OUT_DIR="${RESULTS_DIR}/6.Functional_Profiling"
mkdir -p "$SUB_OUT_DIR"

# Concatenate forward and reverse reads for temporary input fastq
TEMP_FASTQ="${SUB_OUT_DIR}/${FILE_NAME}.temp.fastq"
zcat "$QC_DECONTAM_FASTQ1" "$QC_DECONTAM_FASTQ2" > "$TEMP_FASTQ"

# Set MetaPhlAn options for HUMAnN
METAPHLAN_OPTIONS="-t rel_ab_w_read_stats \
  --skip_unclassified_estimation \
  --index ${latest_humann_db}"

# Run HUMAnN
humann \
  --input "$TEMP_FASTQ" \
  --output "$SUB_OUT_DIR" \
  --output-basename "$FILE_NAME" \
  --nucleotide-database "$CHOCO" \
  --protein-database "$UNIREF" \
  --metaphlan-options "$METAPHLAN_OPTIONS" \
  --prescreen-threshold 0.01 \
  --remove-temp-output \
  --threads "$CPU" \
  --verbose

# Remove temporary fastq file
rm "$TEMP_FASTQ"

echo " "
echo "*** Metagenomics profiling pipeline complete ***"
echo "Elapsed time: $(($SECONDS / 3600)) hr : $(($(($SECONDS % 3600)) / 60)) min : $(($SECONDS % 60)) sec"
echo " "