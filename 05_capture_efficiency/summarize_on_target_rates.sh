#!/bin/bash
# Summarize per-sample on-target rates from kallisto run_info.json files.

OUT_DIR="${KALLISTO_OUTPUT_DIR:-$PWD/subsample_trinity_test/kallisto_on_target}"
RESULT_FILE="${OUT_DIR}/on_target_rates_summary.txt"

echo -e "Sample\tType\tn_processed\tn_pseudoaligned\tn_unique\ton_target_rate(%)" > "$RESULT_FILE"

for dir in ${OUT_DIR}/*_uncaptured ${OUT_DIR}/*_captured; do
    [ -d "$dir" ] || continue
    sample=$(basename "$dir")
    
    # Identify captured and uncaptured libraries.
    if [[ "$sample" == *_captured ]]; then
        type="captured"
        sp=${sample%_captured}
    else
        type="uncaptured"
        sp=${sample%_uncaptured}
    fi
    
    json="${dir}/run_info.json"
    
    if [ ! -f "$json" ]; then
        echo "[SKIP] $sample: run_info.json is missing."
        continue
    fi
    
    # Extract the processed, pseudoaligned and unique counts.
    n_processed=$(grep -oP '"n_processed": \K[0-9]+' "$json")
    n_pseudoaligned=$(grep -oP '"n_pseudoaligned": \K[0-9]+' "$json")
    n_unique=$(grep -oP '"n_unique": \K[0-9]+' "$json")
    
    # Calculate the on-target percentage.
    if [ -n "$n_processed" ] && [ "$n_processed" -gt 0 ]; then
        rate=$(echo "scale=4; $n_pseudoaligned / $n_processed * 100" | bc)
    else
        rate="NA"
    fi
    
    echo -e "${sp}\t${type}\t${n_processed}\t${n_pseudoaligned}\t${n_unique}\t${rate}" >> "$RESULT_FILE"
done

echo "Summary saved to $RESULT_FILE"
echo ""
echo "========== Summary preview =========="
column -t "$RESULT_FILE"
