#!/usr/bin/env bash
#SBATCH -p gpu
#SBATCH -J popgen_miniprot  # Slurm job name
#SBATCH -c 30  # Use the allocated CPUs for miniprot threads.
#SBATCH --mem=30G  # Slurm memory allocation
#SBATCH -o %j.log  # Standard output log
#SBATCH -e %j.err  # Standard error log

# 1. Load required modules.
module load miniprot
module load cdhit

# 2. Configure inputs.
# The miniprot query must be protein FASTA.
TRANSCRIPTOME="${REFERENCE_PROTEINS:-protein.fa}"
SUPERCONTIGS="${SUPERCONTIG_REFERENCE:-final_clean_supercontigs.fasta}"
OUTDIR="regions25"
SCRIPT="${REGION_CLASSIFIER:-./classify_supercontig_regions.py}"

# 3. Run the region classification script.
# Set -t to the Slurm CPU allocation.
# The wrapper passes a minimum of 25 amino acids.
python3 "$SCRIPT" \
    -r "$TRANSCRIPTOME" \
    -q "$SUPERCONTIGS" \
    -o "$OUTDIR" \
    -t "$SLURM_CPUS_PER_TASK" \
    --min_aa 25 \
    --cdhit_id 0.95 || exit 1

# 4. Sort the BED files for downstream tools.
echo "[POST-PROCESS] Sorting BED files..."
if [ -d "$OUTDIR" ]; then
    for bed in $OUTDIR/*.bed; do
        # Skip already sorted BED files.
        if [[ $bed == *.sorted.bed ]]; then continue; fi
        
        out_bed="${bed%.bed}.sorted.bed"
        sort -k1,1 -k2,2n "$bed" > "$out_bed"
        echo "Sorted: $bed -> $out_bed"
    done
else
    echo "[ERROR] Output directory $OUTDIR not found."
    exit 1
fi

echo "Pipeline finished at `date`"
