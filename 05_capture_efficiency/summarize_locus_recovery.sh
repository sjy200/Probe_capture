#!/bin/bash

# Working directory at script startup.
BASE_DIR="$PWD"

# Species list
SPECIES_LIST="${BASE_DIR}/Probe_nocapture_sp.list"

# Input FASTA directory
FASTA_DIR="$(realpath -m -- "${RECOVERY_FASTA_DIR:-alibaseq_result_cap_vs_no}")"

# Results directory
OUT_DIR="${BASE_DIR}/expression_recovery_analysis_nocapture2"

mkdir -p "$OUT_DIR"
cd "$OUT_DIR" || exit 1

# Check the species list.
if [[ ! -f "$SPECIES_LIST" ]]; then
    echo "[ERROR] Cannot find species list: $SPECIES_LIST"
    exit 1
fi

# Check the FASTA directory.
if [[ ! -d "$FASTA_DIR" ]]; then
    echo "[ERROR] Cannot find FASTA directory: $FASTA_DIR"
    exit 1
fi

# Count the species in the list.
total_sp=$(wc -l < "$SPECIES_LIST")

echo "Total species: $total_sp"

# Initialize the output table.
echo -e "locus\trecovered_species\trecovery_rate" > locus_recovery.txt

# Summarize recovery for each locus.
find "$FASTA_DIR" -maxdepth 1 -name "*.fas" | while read -r fas; do

    locus=$(basename "$fas" .fas)

    recovered=$(grep "^>" "$fas" |
        sed 's/^>//' |
        grep -F -f "$SPECIES_LIST" |
        sort -u |
        wc -l)

    rate=$(echo "scale=4; $recovered / $total_sp" | bc)

    echo -e "${locus}\t${recovered}\t${rate}"

done >> locus_recovery.txt

# Preview the output.
echo "First 20 lines of the results:"
head -20 locus_recovery.txt

echo "Gene recovery rate distribution:"
awk 'NR>1 {print $3}' locus_recovery.txt |
    sort |
    uniq -c |
    sort -k2 -n |
    tail -20

echo "Analysis completed!"
echo "Results: ${OUT_DIR}/locus_recovery.txt"