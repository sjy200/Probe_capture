#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# Match input VCF samples to IDs in target_supercontigs.vcf
# Retain samples present in the target VCF.
# ============================================================

TARGET="${REFERENCE_SAMPLE_VCF:-target_supercontigs.vcf}"

INPUT_DIR="${INPUT_VCF_DIR:-extracted_vcf_results}"

# Write filtered files to a separate output directory.
OUTPUT_DIR="${INPUT_DIR}/filtered_by_target_samples"

# Create the output directory.
mkdir -p "$OUTPUT_DIR"

# Check for bcftools.
if ! command -v bcftools >/dev/null 2>&1; then
    echo "ERROR: bcftools is unavailable. Load or install it first."
    exit 1
fi

if [[ ! -s "$TARGET" ]]; then
    echo "ERROR: Target VCF is missing or empty: $TARGET"
    exit 1
fi

if [[ ! -d "$INPUT_DIR" ]]; then
    echo "ERROR: Input directory does not exist: $INPUT_DIR"
    exit 1
fi

# ------------------------------------------------------------
# Extract sample IDs from the target VCF.
# ------------------------------------------------------------
TARGET_SAMPLES="${OUTPUT_DIR}/target_samples.txt"

bcftools query -l "$TARGET" > "$TARGET_SAMPLES"

if [[ ! -s "$TARGET_SAMPLES" ]]; then
    echo "ERROR: No samples found in the target VCF."
    exit 1
fi

echo "=============================================="
echo "Target VCF sample count: $(wc -l < "$TARGET_SAMPLES")"
echo "Target sample list: $TARGET_SAMPLES"
echo "=============================================="

# Build a set of target sample IDs.
declare -A target_set

while IFS= read -r sample; do
    [[ -n "$sample" ]] && target_set["$sample"]=1
done < "$TARGET_SAMPLES"

# ------------------------------------------------------------
# Subset each VCF to the matching sample IDs.
# ------------------------------------------------------------
shopt -s nullglob
vcf_files=("$INPUT_DIR"/*.vcf)

if [[ ${#vcf_files[@]} -eq 0 ]]; then
    echo "ERROR: No .vcf files found in the input directory."
    exit 1
fi

SUMMARY="${OUTPUT_DIR}/sample_filter_summary.tsv"

printf "VCF_file\tOriginal_samples\tRetained_samples\tRemoved_samples\tStatus\n" \
    > "$SUMMARY"

for vcf in "${vcf_files[@]}"; do

    filename=$(basename "$vcf" .vcf)

    echo ""
    echo ">>> Processing $(basename "$vcf")"

    # Read the current VCF sample list.
    current_samples="${OUTPUT_DIR}/${filename}.original_samples.txt"
    keep_samples="${OUTPUT_DIR}/${filename}.keep_samples.txt"

    bcftools query -l "$vcf" > "$current_samples"

    original_count=$(wc -l < "$current_samples")
    : > "$keep_samples"

    # Keep only IDs present in the target VCF.
    while IFS= read -r sample; do
        if [[ -n "$sample" && ${target_set["$sample"]+yes} ]]; then
            printf '%s\n' "$sample" >> "$keep_samples"
        fi
    done < "$current_samples"

    retained_count=$(wc -l < "$keep_samples")
    removed_count=$((original_count - retained_count))

    # Skip VCFs with an empty sample intersection.
    if [[ "$retained_count" -eq 0 ]]; then
        echo "WARNING: Skipping file because no sample IDs match the target VCF."
        printf "%s\t%d\t0\t%d\tNO_SHARED_SAMPLES\n" \
            "$(basename "$vcf")" "$original_count" "$removed_count" \
            >> "$SUMMARY"
        continue
    fi

    # Write the sample subset and retain variant records.
    output_vcf="${OUTPUT_DIR}/${filename}.vcf"

    bcftools view \
        --samples-file "$keep_samples" \
        --output-type v \
        --output-file "$output_vcf" \
        "$vcf"

    printf "%s\t%d\t%d\t%d\tOK\n" \
        "$(basename "$vcf")" "$original_count" \
        "$retained_count" "$removed_count" >> "$SUMMARY"

    echo "Original samples: $original_count"
    echo "Retained samples: $retained_count"
    echo "Removed samples: $removed_count"
    echo "Output VCF: $output_vcf"

done

echo ""
echo "=============================================="
echo "Sample filtering complete."
echo "Output directory: $OUTPUT_DIR"
echo "Sample filtering summary: $SUMMARY"
echo "Target sample IDs: $TARGET_SAMPLES"
echo "=============================================="
