#!/usr/bin/env bash
# Run from the reference FASTA working directory.

# 1. Build the Salmon index.
salmon index -t ./SBRA19.contigs.fasta -i SBRA19_salmon_index -k 31

# 2. Quantify expression from the original probe-design cDNA reads.
salmon quant -i SBRA19_salmon_index \
  -l A \
  -1 "${REFERENCE_READ_1:?Set REFERENCE_READ_1 to the reference cDNA R1 FASTQ}" \
  -2 "${REFERENCE_READ_2:?Set REFERENCE_READ_2 to the reference cDNA R2 FASTQ}" \
  -o SBRA19_quant \
  -p 64
