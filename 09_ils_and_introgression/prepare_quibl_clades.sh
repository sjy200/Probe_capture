#!/usr/bin/env bash
# Prepare one tree set for each triplet in quibl_clades.tsv.
set -euo pipefail

script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
tree_file="${1:-rooted_cleaned.treefile}"
clade_root="${2:-.}"

{
    IFS= read -r header
    while IFS=$'\t' read -r clade taxa; do
        clade_dir="$clade_root/$clade"
        mkdir -p "$clade_dir"
        printf '%s\n' "$taxa" > "$clade_dir/ingroup.txt"
        "${TREE_PRUNING_PYTHON:-python3}" "$script_dir/prune_gene_trees_for_quibl.py" \
            "$clade_dir/ingroup.txt" "$tree_file" "$clade_dir" Ovalipes-punctatus
    done
} < "$script_dir/quibl_clades.tsv"
