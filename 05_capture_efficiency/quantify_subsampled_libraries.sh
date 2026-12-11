#!/bin/bash
# Usage: bash quantify_subsampled_libraries.sh

THREAD=36
INDEX_DIR="${KALLISTO_INDEX_DIR:-kallisto_indexes}"
WORK_DIR="${CAPTURE_SUBSAMPLE_DIR:-$PWD/subsample_trinity_test}"
OUT_DIR="${WORK_DIR}/kallisto_on_target"
mkdir -p "$OUT_DIR"

# Stage the study index when a full index path was not supplied.
INDEX="${KALLISTO_INDEX:-${OUT_DIR}/SBRA19.idx}"
if [ -z "${KALLISTO_INDEX:-}" ] && [ ! -f "$INDEX" ]; then
    source_index="${INDEX_DIR}/SBRA19.idx"
    if [ ! -f "$source_index" ] || [ ! -r "$source_index" ]; then
        echo "[ERROR] Cannot read kallisto index: $source_index" >&2
        exit 1
    fi
    cp -- "$source_index" "$INDEX" || exit 1
fi
if [ ! -f "$INDEX" ] || [ ! -r "$INDEX" ]; then
    echo "[ERROR] Cannot read kallisto index: $INDEX" >&2
    exit 1
fi

echo "Using index: $INDEX"

# Iterate over all subsampled libraries.
for dir in ${WORK_DIR}/*_uncaptured ${WORK_DIR}/*_captured; do
    [ -d "$dir" ] || continue
    sp_type=$(basename "$dir")          # e.g. Anomalifrons_lightana_uncaptured
    
    fq1=$(ls ${dir}/*_sub_1.fastq.gz 2>/dev/null | head -1)
    fq2=$(ls ${dir}/*_sub_2.fastq.gz 2>/dev/null | head -1)
    
    if [ -z "$fq1" ] || [ -z "$fq2" ]; then
        echo "[SKIP] $sp_type: paired subsampled FASTQ files are missing."
        continue
    fi
    
    out_prefix="${OUT_DIR}/${sp_type}"
    
    # Reuse existing quantification results.
    if [ -f "${out_prefix}/abundance.tsv" ]; then
        echo "[SKIP] $sp_type: quantification is complete."
        continue
    fi
    
    echo "[$(date '+%F %T')] Quantifying $sp_type"
    kallisto quant -i "$INDEX" \
                   -o "$out_prefix" \
                   -t $THREAD \
                   "$fq1" "$fq2" \
                   > "${out_prefix}.log" 2>&1
    
    if [ $? -eq 0 ]; then
        echo "[$(date '+%F %T')] Finished $sp_type"
    else
        echo "[$(date '+%F %T')] Quantification failed for $sp_type; see ${out_prefix}.log"
    fi
done

echo "All kallisto quantification jobs have finished."
