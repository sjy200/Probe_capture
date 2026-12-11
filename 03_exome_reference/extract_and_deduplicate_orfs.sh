#!/bin/bash

# Configuration
PARALLEL_JOBS=5  # Number of species processed concurrently.
CPU_PER_JOB=10  # CPU cores allocated to CD-HIT for each species.
CDHIT_OUT_DIR="./CD-Hit_out"
# ============================================

# Create the CD-HIT output directory.
mkdir -p "$CDHIT_OUT_DIR"

# Find FASTA files in the working directory.
fasta_files=(*.fasta)

# Check that there are FASTA inputs.
if [ ${#fasta_files[@]} -eq 0 ] || [ "${fasta_files[0]}" == "*.fasta" ]; then
    echo "ERROR: No .fasta files found in the working directory."
    exit 1
fi

echo "Processing up to ${PARALLEL_JOBS} species concurrently with ${CPU_PER_JOB} CPUs per species."
echo "Starting ORF processing."
echo "------------------------------------------------"

# ============================================
# Process one species.
# ============================================
process_species() {
    local fasta="$1"
    local base_name="${fasta%.fasta}"
    local run_log="${base_name}_run.log"
    
    # Set the final CD-HIT output paths.
    local pep_out="${CDHIT_OUT_DIR}/${base_name}.non_redundant_protein.pep"
    local cds_out="${CDHIT_OUT_DIR}/${base_name}.non_redundant_protein.cds"

    # Recheck the final outputs before processing this species.
    if [ -f "$pep_out" ] && [ -f "$cds_out" ]; then
        echo "[SKIP] Final CD-HIT outputs exist for $base_name."
        return 0
    fi

    echo "[START] Processing $base_name; log: $run_log"

    {
        echo "==== Processing $base_name ===="
        
        # TransDecoder writes the ORFs in a nested output directory.
        local trans_out_dir="${base_name}_transdecoder_dir"
        local pep_in="${trans_out_dir}/${fasta}.transdecoder_dir/longest_orfs.pep"
        local cds_in="${trans_out_dir}/${fasta}.transdecoder_dir/longest_orfs.cds"

        # Check if TransDecoder ORF outputs already exist.
        if [ -f "$pep_in" ] && [ -f "$cds_in" ]; then
            echo "[SKIP] Using existing TransDecoder ORF outputs for CD-HIT."
        else
            echo "[1/3] Running TransDecoder.LongOrfs."
            TransDecoder.LongOrfs -t "$fasta" -O "$trans_out_dir"
        fi

        # Verify that both ORF outputs exist before clustering.
        if [ ! -f "$pep_in" ] || [ ! -f "$cds_in" ]; then
            echo "[ERROR] longest_orfs.pep or longest_orfs.cds is missing; skipping this species."
            echo "Expected protein ORF path: $pep_in"
            return 1
        fi
        
        # 2. cd-hit (Protein)
        echo "[2/3] Deduplicating proteins with cd-hit using ${CPU_PER_JOB} CPUs."
        cd-hit -i "$pep_in" -o "$pep_out" -c 1.0 -n 5 -M 0 -d 0 -T "$CPU_PER_JOB"
        
        # 3. cd-hit-est (CDS)
        echo "[3/3] Deduplicating CDS with cd-hit-est using ${CPU_PER_JOB} CPUs."
        cd-hit-est -i "$cds_in" -o "$cds_out" -c 1.0 -n 5 -M 0 -d 0 -T "$CPU_PER_JOB"
        
        echo "==== Finished $base_name successfully ===="
    } > "$run_log" 2>&1

    local exit_status=$?
    # Report the process exit status.
    if [ $exit_status -eq 0 ]; then
        echo "[OK] Finished $base_name."
    else
        echo "[ERROR] Failed to process $base_name; see $run_log."
    fi
    return $exit_status
}

# ============================================
# Use a FIFO as a semaphore for the background jobs.
# ============================================
FIFO_FILE="/tmp/multiprocess_fifo_$$"
mkfifo "$FIFO_FILE"
exec 6<>"$FIFO_FILE"
rm "$FIFO_FILE"

# Write one token per available job slot.
for ((i=0; i<PARALLEL_JOBS; i++)); do
    echo >&6
done

# Dispatch species jobs.
for fasta in "${fasta_files[@]}"; do
    base_name="${fasta%.fasta}"
    pep_out="${CDHIT_OUT_DIR}/${base_name}.non_redundant_protein.pep"
    cds_out="${CDHIT_OUT_DIR}/${base_name}.non_redundant_protein.cds"

    # Skip a completed species before acquiring a job slot.
    if [ -f "$pep_out" ] && [ -f "$cds_out" ]; then
        echo "[SKIP] Final CD-HIT outputs exist for $base_name."
        continue
    fi

    # Wait for an available job slot.
    read -u6
    (
        process_species "$fasta"
        echo >&6  # Return a job slot when processing finishes.
    ) &
done

# Wait for the background jobs.
wait

# Close the FIFO.
exec 6>&-

echo "------------------------------------------------"
echo "Finished processing all species."
