#!/bin/bash

INPUT_DIR=$1
PROJECT_DIR=$2

if [ -z "$INPUT_DIR" ] || [ -z "$PROJECT_DIR" ]; then
    echo "Usage: $0 <input_dir> <project_dir>"
    exit 1
fi

TREE_ALIGN_DIR="$PROJECT_DIR/trees_and_alignments"
mkdir -p "$TREE_ALIGN_DIR"

# Process one locus alignment.
run_iqtree() {
    fas="$1"
    base=$(basename "$fas" .fas)
    outdir="$TREE_ALIGN_DIR/${base}_orthogroup"
    mkdir -p "$outdir"

    echo ">>> Running IQ-TREE: $base"

    iqtree3 -s "$fas" \
        -m MFP \
        -T 1 \
        -B 1000 \
        --bnni \
        -pre "$outdir/tmp_$base"

    mv "$outdir/tmp_${base}.treefile" "$outdir/input.tree"
    cp "$fas" "$outdir/input.fasta"
}

export -f run_iqtree
export TREE_ALIGN_DIR

# Run the per-locus function with GNU Parallel.
find "$INPUT_DIR" -name "*.fas" | parallel -j 80 run_iqtree {}
