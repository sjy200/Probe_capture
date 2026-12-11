#!/usr/bin/env bash
# Generate the AliBaSeq reference-versus-reference hit table.
set -euo pipefail

reference="${ALIBASEQ_SELF_REFERENCE:-ref.fasta}"
output_dir="${ALIBASEQ_SELF_BLAST_DIR:-refblast}"

mkdir -p "$output_dir"
makeblastdb -in "$reference" -dbtype nucl -out "$output_dir/ref_db"
blastn -query "$reference" \
    -db "$output_dir/ref_db" \
    -out "$output_dir/ref_vs_ref.blast" \
    -outfmt 6 \
    -evalue 1e-5 \
    -num_threads 100
