#!/bin/bash
#SBATCH -p blade
#SBATCH -c 9
#SBATCH --mem=3G
#SBATCH -J macse_trimal_dual_output

# Path and analysis configuration
module load java
source "${CONDA_SH:?Set CONDA_SH to the path of conda.sh}"
conda activate seqkit

MACSE_JAR="${MACSE_JAR:-macse_v2.07.jar}"

# 1. Input directory for raw locus FASTA files.
INPUT_DIR="${MACSE_INPUT_DIR:-sequence_32sp}"

# 2. Translation table 5 is the invertebrate mitochondrial code.
GC_DEF=5

# 3. trimAl gap threshold.
TRIMAL_GT=0.3

# 4. Maximum number of concurrent jobs.
MAX_JOBS=9
# =================================================

# Create separate NT, AA and log directories.
ALIGNED_DIR="1_aligned"
TRIMMED_NT_DIR="2_trimmed_NT"
TRIMMED_AA_DIR="2_trimmed_AA"
LOG_DIR="logs"

mkdir -p "$ALIGNED_DIR" "$TRIMMED_NT_DIR" "$TRIMMED_AA_DIR" "$LOG_DIR"

echo "Starting the MACSE and trimAl workflow."

process_gene() {
    local file="$1"
    local filename
    filename=$(basename "$file")
    local basename="${filename%.*}"
    local log_file="$LOG_DIR/${basename}.log"
    
    echo "[START] Processing $basename; log: $log_file"
    
    {
        echo "========== Step 1: MACSE alignment =========="
        java -jar "$MACSE_JAR" -prog alignSequences \
            -seq "$file" \
            -out_NT "$ALIGNED_DIR/${basename}_aligned_NT.fasta" \
            -out_AA "$ALIGNED_DIR/${basename}_aligned_AA.fasta" \
            -gc_def $GC_DEF
        
        if [ ! -s "$ALIGNED_DIR/${basename}_aligned_NT.fasta" ] || [ ! -s "$ALIGNED_DIR/${basename}_aligned_AA.fasta" ]; then
            echo "[ERROR] MACSE alignment failed." >&2
            return 1
        fi
        
        # Replace MACSE frameshift markers in the NT and AA alignments.
        sed -i 's/!/N/g' "$ALIGNED_DIR/${basename}_aligned_NT.fasta"
        sed -i 's/!/X/g' "$ALIGNED_DIR/${basename}_aligned_AA.fasta"

        echo "========== Step 2: trimAl trimming =========="
        # Trim the amino acid alignment.
        trimal -in "$ALIGNED_DIR/${basename}_aligned_AA.fasta" \
               -out "$TRIMMED_AA_DIR/${basename}.fasta" \
               -gt $TRIMAL_GT
               
        # Back-translate the retained AA columns to the NT alignment.
        trimal -in "$ALIGNED_DIR/${basename}_aligned_AA.fasta" \
               -backtrans "$ALIGNED_DIR/${basename}_aligned_NT.fasta" \
               -out "$TRIMMED_NT_DIR/${basename}.fasta" \
               -gt $TRIMAL_GT

        if [ ! -s "$TRIMMED_NT_DIR/${basename}.fasta" ] || [ ! -s "$TRIMMED_AA_DIR/${basename}.fasta" ]; then
            echo "[ERROR] trimAl returned an empty alignment." >&2
            return 1
        fi

        echo "========== Step 3: Normalize FASTA headers =========="
        sed -i '/^>/ s/ .*//' "$TRIMMED_NT_DIR/${basename}.fasta"
        sed -i '/^>/ s/ .*//' "$TRIMMED_AA_DIR/${basename}.fasta"

        echo "[OK] Trimmed $basename and saved paired NT and AA alignments."

    } > "$log_file" 2>&1
    
    if [ $? -eq 0 ]; then
        echo "[OK] Finished $basename."
    else
        echo "[ERROR] Failed to process $basename; see $log_file."
    fi
}

for file in "$INPUT_DIR"/*.fasta "$INPUT_DIR"/*.fa "$INPUT_DIR"/*.fas; do
    [ -e "$file" ] || continue
    process_gene "$file" &
    
    while [ $(jobs -rp | wc -l) -ge $MAX_JOBS ]; do
        sleep 1
    done
done

wait

echo "------------------------------------------------"
echo "Completed all alignment jobs."
echo "Trimmed nucleotide alignments: $TRIMMED_NT_DIR/"
echo "Trimmed amino acid alignments: $TRIMMED_AA_DIR/"