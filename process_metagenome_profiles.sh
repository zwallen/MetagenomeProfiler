#!/bin/bash

set -euo pipefail

##### ARGUMENT PARSING #####

# Set usage message
usage() {
cat <<'EOF'

Usage:
  process_metagenome_dataset.sh \
    -i /path/to/profiles_directory \
    -o /path/to/output_directory 

Required:
  -i  Directory containing multiple metagenome profiles from running the 
      process metagenome dataset script and metagenome profiling workflow.
  -o  Parent directory for putting output.

Expected file and directory naming:
  Each profile directory in the input directory should have the default naming
  conventions that is outputted by the metagenome profiling workflow. If 
  result directories and file names have been renamed, this script will error.

EOF
}

# Initialize variables
IN_DIR=""
OUT_DIR=""

# Parse arguments
while getopts ":hi:o:r:s:" opt; do
  case "$opt" in
    h) usage; exit 0 ;;
    i) IN_DIR="${OPTARG%/}" ;;
    o) OUT_DIR="${OPTARG%/}" ;;
    \?) echo "ERROR: Invalid option: -$OPTARG"; exit 1 ;;
    :)  echo "ERROR: Option -$OPTARG requires an argument"; exit 1 ;;
  esac
done

##### CHECK ARGUMENTS #####

# Input and output

## Make sure required arguments are specified
if [[ -z "$IN_DIR" || -z "$OUT_DIR" ]]; then
  echo "ERROR: -i and -o are required"
  exit 1
fi

## Check input directory exists
if [[ ! -d "$IN_DIR" ]]; then
  echo "ERROR: Input directory does not exist"
  exit 1
fi

## Create output directory if not existing already
mkdir -p "$OUT_DIR"

##### INPUT DIRECTORY PARSING #####

# Capture profile file paths
TAXA_PROFILES=()
HUMANN_TAXA_PROFILES=()
HUMANN_GENE_PROFILES=()
HUMANN_RXN_PROFILES=()
HUMANN_PATH_PROFILES=()
for dir in "${IN_DIR}"/*; do
  NAME="${dir##*/}"

  TAXA_DIR="${dir}/5.Taxonomic_Profiling"
  if [[ -d "$TAXA_DIR" ]]; then
    TAXA_PROFILES+=("${TAXA_DIR}/${NAME}_metaphlan_rel_ab.tsv")
  fi

  HUMANN_DIR="${dir}/6.Functional_Profiling"
  if [[ -d "$HUMANN_DIR" ]]; then
    HUMANN_TAXA_PROFILES+=("${HUMANN_DIR}/${NAME}_1_metaphlan_profile.tsv")
    HUMANN_GENE_PROFILES+=("${HUMANN_DIR}/${NAME}_2_genefamilies.tsv")
    HUMANN_RXN_PROFILES+=("${HUMANN_DIR}/${NAME}_3_reactions.tsv")
    HUMANN_PATH_PROFILES+=("${HUMANN_DIR}/${NAME}_4_pathabundance.tsv")
  fi
done

# Give summary of file parsing
echo " "
echo "*** Input directory:  $IN_DIR"
echo "*** Output directory: $OUT_DIR"
echo " "
echo "*** Found ${#TAXA_PROFILES[@]} MetaPhlAn taxonomic profile(s)"
echo "*** Found ${#HUMANN_TAXA_PROFILES[@]} HUMAnN taxonomic profile(s)"
echo "*** Found ${#HUMANN_GENE_PROFILES[@]} HUMAnN gene profile(s)"
echo "*** Found ${#HUMANN_RXN_PROFILES[@]} HUMAnN reaction profile(s)"
echo "*** Found ${#HUMANN_PATH_PROFILES[@]} HUMAnN pathway profile(s)"
echo " "

##### MERGE PROFILES #####

# Merge taxonomic profiles
echo " "
echo "Merging taxonomic profiles..."

MERGED_TAXA_PROFILE="${OUT_DIR}/metaphlan_rel_ab.tsv"
merge_metaphlan_tables.py \
  "${TAXA_PROFILES[@]}" \
  -o "$MERGED_TAXA_PROFILE" \
  --overwrite
sed -i 's/_metaphlan_rel_ab//g' "$MERGED_TAXA_PROFILE"

MERGED_HUMANN_TAXA_PROFILE="${OUT_DIR}/humann_metaphlan_rel_ab.tsv"
merge_metaphlan_tables.py \
  "${HUMANN_TAXA_PROFILES[@]}" \
  -o "$MERGED_HUMANN_TAXA_PROFILE" \
  --overwrite
sed -i 's/_1_metaphlan//g' "$MERGED_HUMANN_TAXA_PROFILE"

echo "Done"
echo " "

# Merge functional profiles
echo " "
echo "Merging functional profiles..."
echo " "

TEMP_DIR="${OUT_DIR}/tmp"
mkdir -p "$TEMP_DIR"

echo " "
echo "Copying functional profiles to temp directory ${TEMP_DIR}"

cp "${HUMANN_GENE_PROFILES[@]}" "$TEMP_DIR"
cp "${HUMANN_RXN_PROFILES[@]}" "$TEMP_DIR"
cp "${HUMANN_PATH_PROFILES[@]}" "$TEMP_DIR"

echo "Done"
echo " "

echo " "
echo "Merging gene families..."

MERGED_HUMANN_GENE_PROFILE="${OUT_DIR}/humann_genefamilies.tsv"
humann_join_tables \
  -i "$TEMP_DIR" \
  -o "$MERGED_HUMANN_GENE_PROFILE" \
  --file_name _2_genefamilies
HEADER="$(head -n1 "$MERGED_HUMANN_GENE_PROFILE" | awk -F'\t' '{print $1}')"
sed -i "s/${HEADER}/GeneFamily/" "$MERGED_HUMANN_GENE_PROFILE"
sed -i "1i ${HEADER}" "$MERGED_HUMANN_GENE_PROFILE"

echo "Done"
echo " "

echo " "
echo "Merging reactions..."

MERGED_HUMANN_RXN_PROFILE="${OUT_DIR}/humann_reactions.tsv"
humann_join_tables \
  -i "$TEMP_DIR" \
  -o "$MERGED_HUMANN_RXN_PROFILE" \
  --file_name _3_reactions
HEADER="$(head -n1 "$MERGED_HUMANN_RXN_PROFILE" | awk -F'\t' '{print $1}')"
sed -i "s/${HEADER}/Reaction/" "$MERGED_HUMANN_RXN_PROFILE"
sed -i "1i ${HEADER}" "$MERGED_HUMANN_RXN_PROFILE"

echo "Done"
echo " "

echo " "
echo "Merging pathways..."

MERGED_HUMANN_PATH_PROFILE="${OUT_DIR}/humann_pathabundance.tsv"
humann_join_tables \
  -i "$TEMP_DIR" \
  -o "$MERGED_HUMANN_PATH_PROFILE" \
  --file_name _4_pathabundance
HEADER="$(head -n1 "$MERGED_HUMANN_PATH_PROFILE" | awk -F'\t' '{print $1}')"
sed -i "s/${HEADER}/Pathway/" "$MERGED_HUMANN_PATH_PROFILE"
sed -i "1i ${HEADER}" "$MERGED_HUMANN_PATH_PROFILE"

echo "Done"
echo " "

rm -r "$TEMP_DIR"

echo " "
echo "*** Merging of metagenome profiles complete ***"
echo " "
