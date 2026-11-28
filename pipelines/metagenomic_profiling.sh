#!/bin/bash

##############################################################
# Whole Genome Shotgun Metagenomic Processing Pipeline       #
# Last updated: 18 Nov 2022                                  #
#                                                            #
# Description: This is a wrapper program that wraps various  #
# programs to process raw paired-end whole genome shotgun    #
# metagenomic sequences. The end product of this pipeline    #
# is taxonomic and functional (gene and pathway) abundances  #
# that are ready for further statistical analyses.           #
##############################################################

# Argument parsing
while getopts ":h1:2:o:r:m:t:" opt; do
  case $opt in
    h)
    echo " Parameters:                                                "
    echo "     -h    Print the parameter list below then exit.        "
    echo "                                                            "
    echo " Required analysis parameters                               "
    echo "     -1    Path to fastq file for the forward (R1) reads.   "
    echo "     -2    Path to fastq file for the forward (R2) reads.   "
    echo "     -o    Directory to put output of pipeline.             "
    echo "     -r    (Optional) Host reference genome to use, either  "
    echo "           'human' or 'mouse'. Default is to use human.     "
    echo "     -m    (Optional) Max memory in MB to use when running  "
    echo "           pipeline steps. Will be calculated from available"
    echo "           memory if not provided.                          "
    echo "     -t    (Optional) Number of threads (CPUs) to use for   "
    echo "           programs that allow parallelization. Will be     "
    echo "           calculated from available threads/cores if not   "
    echo "           not provided.                                    "
    exit 0
    ;;
    1) FILE1="$OPTARG"
    ;;
    2) FILE2="$OPTARG"
    ;;
    o) OUT_DIR=$(echo $OPTARG | sed 's#/$##')
    ;;
    r) REF_GENOME="$OPTARG"
    ;;
    m) MAX_MEM="$OPTARG"
    ;;
    t) CPU="$OPTARG"
    ;;
    \?) echo "Invalid option: $OPTARG" 1>&2; exit 1
    ;;
    :) echo "Invalid option: $OPTARG requires an argument" 1>&2; exit 1
    ;;
  esac
done

##### CHECK ARGUMENTS #####

# Input data
if [[ -z "$FILE1" ]] && [[ -z "$FILE2" ]]; then
  echo "ERROR: Argument -1 and -2 is required"
  exit 1
fi

if echo $FILE1 | grep -q ".fastq.gz"; then
  SEQ_EXT=fastq.gz
elif echo $FILE1 | grep -q ".fastq"; then
  SEQ_EXT=fastq
elif echo $FILE1 | grep -q ".fq.gz"; then
  SEQ_EXT=fq.gz
elif echo $FILE1 | grep -q ".fq"; then
  SEQ_EXT=fq
else
  echo "ERROR: Fastq file extensions should be .fastq[.gz] OR .fq[.gz]"
  exit 1
fi

found_1=$(echo $FILE1 | grep -q "_R1")
found_2=$(echo $FILE2 | grep -q "_R2")
if [[ -n "$found_1" ]] && [[ -n "$found_2" ]]; then
  echo "ERROR: Sequences in input directory expected to be paired-end Illumina"
  echo "fastq files whose file names contain the strings '_R1' and '_R2'"
  exit 1
fi

# Output directory
if [[ -z "$OUT_DIR" ]]; then
  echo "ERROR: Argument -o is required, supply an output directory"
  exit 1
fi

if [[ ! -d "$OUT_DIR" ]]; then
  echo "ERROR: Argument -o should be a directory, supply an output directory"
  exit 1
fi

# Reference genome
if [[ ! -z "$REF_GENOME" ]]; then
  if [[ "$REF_GENOME" != "human" ]] && [[ "$REF_GENOME" != "mouse" ]]; then
    echo "ERROR: Argument -r should be either 'human' or 'mouse'"
    exit 1
  fi
fi

# Max memory
if [[ -z "$MAX_MEM" ]]; then
  MAX_MEM=$(free -m | awk '/^Mem:/ {printf "%d", $7 * 0.8}')
fi

if [[ ! "$MAX_MEM" =~ ^[0-9]+$ ]] || (( MAX_MEM <= 0 )); then
  echo "ERROR: Argument -m should be a positive integer"
  exit 1
fi

# Number of threads (CPUs)
if [[ -z "$CPU" ]]; then
  CPU=$(nproc)
fi

if [[ ! "$CPU" =~ ^[0-9]+$ ]] || (( CPU <= 0 )); then
  echo "ERROR: Argument -t should be a positive integer"
  exit 1
fi

# Start run time capture
SECONDS=0

##### SET LOCATIONS OF REFERENCE GENOMES AND DATABASES #####

REF_PATH=~/miniconda3/envs/microbiome_workbench/opt/genome_references
if [[ "$REF_GENOME" == "human" ]] || [[ -z "$REF_GENOME" ]]; then
  REF_FILE=${REF_PATH}/GCF_000001405.40_GRCh38.p14_genomic.fna
  REF_BUILD=1
fi
if [[ "$REF_GENOME" == "mouse" ]]; then
  REF_FILE=${REF_PATH}/GCF_000001635.27_GRCm39_genomic.fna
  REF_BUILD=2
fi

DB_PATH=~/miniconda3/envs/microbiome_workbench/opt/humann_databases
CHOCO=${DB_PATH}/chocophlan
UNIREF=${DB_PATH}/uniref

##### CREATE DIRECTORY FOR PIPELINE OUTPUT #####

DATE=$(date | awk '{print $3"_"$2"_"$6}')
FILE_NAME=$(
  echo $FILE1 | \
  awk -F '/' '{print $NF}' | \
  awk -F '_R1' '{print $1}'
)
RESULTS_DIR="${OUT_DIR}/${FILE_NAME}_${DATE}"
mkdir -p $RESULTS_DIR

echo " "
echo "*** Directory for metagenomic pipeline output: ${RESULTS_DIR} ***"
echo " "

##### INITIAL FASTQC REPORT #####

echo " "
echo "*** Running FastQC on input fastq files ***"
echo " "

SUB_OUT_DIR=${RESULTS_DIR}/1.FastQC_Initial_Reports
mkdir -p $SUB_OUT_DIR

fastqc \
  $FILE1 \
  $FILE2 \
  -d $SUB_OUT_DIR \
  --outdir $SUB_OUT_DIR \
  > ${SUB_OUT_DIR}/${FILE_NAME}.log 2>&1

echo " "
echo "*** Initial FastQC reports complete ***"
echo " "

##### QC AND LOW-COMPLEXITY SEQUENCE FILTERING #####

echo " "
echo "*** Performing QC and low-complexity sequence filtering ***"
echo " "

SUB_OUT_DIR=${RESULTS_DIR}/2.Quality_Controlled_Sequences
mkdir -p $SUB_OUT_DIR

bbduk.sh \
  in=${FILE1} \
  in2=${FILE2} \
  out=${SUB_OUT_DIR}/${FILE_NAME}_R1.fastq.gz \
  out2=${SUB_OUT_DIR}/${FILE_NAME}_R2.fastq.gz \
  outm=${SUB_OUT_DIR}/Filtered_Sequences/${FILE_NAME}_R1.fastq.gz \
  outm2=${SUB_OUT_DIR}/Filtered_Sequences/${FILE_NAME}_R2.fastq.gz \
  stats=${SUB_OUT_DIR}/${FILE_NAME}_stats.txt \
  ftm=5 tpe tbo qtrim=rl trimq=25 minlen=50 ref=adapters,phix \
  entropy=0.5 entropywindow=50 entropyk=5 \
  t=${CPU} -Xmx${MAX_MEM}m \
  > ${SUB_OUT_DIR}/${FILE_NAME}.log 2>&1

QC_FILE1=${SUB_OUT_DIR}/${FILE_NAME}_R1.fastq.gz
QC_FILE2=${SUB_OUT_DIR}/${FILE_NAME}_R2.fastq.gz

echo " "
echo "*** QC and low-complexity sequence filtering complete ***"
echo " "

##### REMOVAL OF HOST SEQUENCES #####

echo " "
echo "*** Performing removal of contaminant host sequences ***"
echo " "

SUB_OUT_DIR=${RESULTS_DIR}/3.Decontaminated_Sequences
mkdir -p $SUB_OUT_DIR

bbmap.sh \
  in1=${QC_FILE1} \
  in2=${QC_FILE2} \
  outu1=${SUB_OUT_DIR}/${FILE_NAME}_R1.fastq.gz \
  outu2=${SUB_OUT_DIR}/${FILE_NAME}_R2.fastq.gz \
  outm1=${SUB_OUT_DIR}/${FILE_NAME}_${REF_GENOME}_R1.fastq.gz \
  outm2=${SUB_OUT_DIR}/${FILE_NAME}_${REF_GENOME}_R2.fastq.gz \
  statsfile=${SUB_OUT_DIR}/${FILE_NAME}_stats.log \
  path=${REF_PATH} \
  t=${CPU} -Xmx${MAX_MEM}m \
  > ${SUB_OUT_DIR}/${FILE_NAME}.log 2>&1

mkdir -p ${SUB_OUT_DIR}/Extracted_Host_Sequences
mv ${SUB_OUT_DIR}/*${REF_GENOME}* ${SUB_OUT_DIR}/Extracted_Host_Sequences/

DECONTAM_FILE1=${SUB_OUT_DIR}/${FILE_NAME}_R1.fastq.gz
DECONTAM_FILE2=${SUB_OUT_DIR}/${FILE_NAME}_R2.fastq.gz

echo " "
echo "*** Removal of contaminant host sequences complete ***"
echo " "

##### FINAL FASTQC REPORT #####

echo " "
echo "*** Running final FastQC on processed fastq files ***"
echo " "

SUB_OUT_DIR=${RESULTS_DIR}/4.FastQC_Final_Reports
mkdir -p $SUB_OUT_DIR

fastqc \
  $DECONTAM_FILE1 \
  $DECONTAM_FILE2 \
  -d $SUB_OUT_DIR \
  --outdir $SUB_OUT_DIR \
  > ${SUB_OUT_DIR}/${FILE_NAME}.log 2>&1

echo " "
echo "*** Final FastQC reports complete ***"
echo " "


echo " "
echo "*** Metagenomics profiling pipeline complete ***"
echo "Elapsed time: $(($SECONDS / 3600)) hr : $(($(($SECONDS % 3600)) / 60)) min : $(($SECONDS % 60)) sec"
echo " "