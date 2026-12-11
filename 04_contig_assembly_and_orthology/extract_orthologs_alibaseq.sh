#!/usr/bin/env bash
# Recover orthologous sequences with the reported AliBaSeq settings.
set -euo pipefail

hit_dir="${ALIBASEQ_HIT_DIR:-alibaseq_work}"
reference_hits="${ALIBASEQ_SELF_HITS:-refblast/ref_vs_ref.blast}"
target_fastas="${ALIBASEQ_TARGET_FASTAS:-fasta_ORP}"
output_dir="${ALIBASEQ_OUTPUT_DIR:-alibaseq_result_cap_vs_no}"

python2 "${ALIBASEQ_PY:-alibaseq.py}" \
    -x a -f M \
    -b "$hit_dir/blast_results/" \
    -r "$hit_dir/rbh_results/" \
    -R "$reference_hits" \
    -t "$target_fastas/" \
    -e 1e-10 --is --amalgamate-hits --ac tdna-tdna \
    -o "$output_dir" --acr tdna-tdna
