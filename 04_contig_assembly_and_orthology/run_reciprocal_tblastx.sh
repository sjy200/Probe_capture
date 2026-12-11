#!/bin/bash
# ==============================
# AliBaSeq pipeline for far-related species
# Probe reference and target species contigs
# ==============================

# Configuration
REF="${ORTHOLOGY_REFERENCE:-SBRA19_fixed.fasta}"
CONTIG_DIR="${ORTHOLOGY_CONTIG_DIR:-contigs}"
OUT_DIR="${ORTHOLOGY_OUTPUT_DIR:-alibaseq_work}"
THREADS=120
# Create directories for forward and reciprocal hits.
mkdir -p $OUT_DIR/blast_results
mkdir -p $OUT_DIR/rbh_results

# 1. Build each contig database and search with the reference.
for CONTIG in ${CONTIG_DIR}/*.fasta; do
    SAMPLE=$(basename $CONTIG .fasta)

    echo "=== Forward search: $SAMPLE ==="
    makeblastdb -in $CONTIG -dbtype nucl -out $OUT_DIR/${SAMPLE}_db

    tblastx -query $REF \
            -db $OUT_DIR/${SAMPLE}_db \
            -out $OUT_DIR/blast_results/${SAMPLE}.blast \
            -outfmt 6 \
            -evalue 1e-5 \
            -num_threads $THREADS
done

# 2. Search the reference database with the contigs.
makeblastdb -in $REF -dbtype nucl -out $OUT_DIR/ref_db
for CONTIG in ${CONTIG_DIR}/*.fasta; do
    SAMPLE=$(basename $CONTIG .fasta)

    echo "=== Reciprocal search: $SAMPLE ==="
    tblastx -query $CONTIG \
            -db $OUT_DIR/ref_db \
            -out $OUT_DIR/rbh_results/${SAMPLE}_reciprocal.blast \
            -outfmt 6 \
            -evalue 1e-5 \
            -num_threads $THREADS
done

