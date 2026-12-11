#!/bin/bash

# Configuration
MAX_JOBS=6  # Maximum number of concurrent Trinity jobs.
MAX_SAMPLE_JOBS=6  # Maximum number of concurrent sampling jobs.
CPU_PER_JOB=10
MEM_PER_JOB="70G"
SUBSAMPLE_GB=0.3  # Approximate target in Gb for the progress log; READ_PAIRS sets the sample size.

# Input paths
PELIST="${CAPTURE_PE_LIST:-PElist}"
UNCAPTURED_DIR="${UNCAPTURED_READ_DIR:-uncaptured_reads}"
CAPTURED_DIR="${CAPTURED_READ_DIR:-captured_reads}"
WORK_DIR="$PWD/subsample_trinity_test"

mkdir -p "$WORK_DIR"

# 0.3 Gb = 300,000,000 bases
# Sample 1,000,000 pairs, approximately 0.3 Gb at 150 bp per mate.
READ_PAIRS=1000000

echo "==============================================="
echo "Starting library processing."
echo "Working directory: $WORK_DIR"
echo "Approximate sampling target: ${SUBSAMPLE_GB} Gb"
echo "Concurrent sampling jobs: $MAX_SAMPLE_JOBS"
echo "Maximum concurrent Trinity jobs: $MAX_JOBS"
echo "CPUs per Trinity job: $CPU_PER_JOB"
echo "Memory per Trinity job: $MEM_PER_JOB"
echo "==============================================="

# Task metadata arrays

declare -a SP_LIST
declare -a TYPE_LIST
declare -a LEFT_LIST
declare -a RIGHT_LIST
declare -a OUTDIR_LIST
declare -a SUB_LEFT_LIST
declare -a SUB_RIGHT_LIST
declare -a TRINITY_OUT_LIST
declare -a EXPECTED_FASTA_LIST
declare -a SAMPLE_STATUS_LIST
declare -a TRINITY_STATUS_LIST

# Active process IDs
declare -a SAMPLE_PIDS
declare -a TRINITY_PIDS

# Tasks queued for Trinity
declare -a READY_QUEUE

SAMPLE_ACTIVE=0
TRINITY_ACTIVE=0
READY_HEAD=0

# 1. Read the species list.

while IFS= read -r sp || [[ -n "$sp" ]]; do

    [[ -z "$sp" || "$sp" =~ ^# ]] && continue

    for TYPE in uncaptured captured; do

        if [ "$TYPE" == "uncaptured" ]; then
            BASE_DIR="$UNCAPTURED_DIR"
        else
            BASE_DIR="$CAPTURED_DIR"
        fi

        left="${BASE_DIR}/${sp}/${sp}_processed_1.fastq.gz"
        right="${BASE_DIR}/${sp}/${sp}_processed_2.fastq.gz"

        if [ ! -f "$left" ] || [ ! -f "$right" ]; then
            echo "[SKIP] $sp $TYPE: paired FASTQ files are missing."
            continue
        fi

        OUTDIR="${WORK_DIR}/${sp}_${TYPE}"
        mkdir -p "$OUTDIR"

        sub_left="${OUTDIR}/${sp}_${TYPE}_sub_1.fastq.gz"
        sub_right="${OUTDIR}/${sp}_${TYPE}_sub_2.fastq.gz"

        trinity_out="${OUTDIR}/trinity_out_${sp}_${TYPE}"
        expected_fasta="${OUTDIR}/trinity_out_${sp}_${TYPE}.Trinity.fasta"

        # Reuse existing assemblies.
        if [ -s "$expected_fasta" ]; then
            echo "[SKIP] ${sp}_${TYPE}: assembly already exists."
            continue
        fi

        i=${#SP_LIST[@]}

        SP_LIST[$i]="$sp"
        TYPE_LIST[$i]="$TYPE"
        LEFT_LIST[$i]="$left"
        RIGHT_LIST[$i]="$right"
        OUTDIR_LIST[$i]="$OUTDIR"
        SUB_LEFT_LIST[$i]="$sub_left"
        SUB_RIGHT_LIST[$i]="$sub_right"
        TRINITY_OUT_LIST[$i]="$trinity_out"
        EXPECTED_FASTA_LIST[$i]="$expected_fasta"

        SAMPLE_STATUS_LIST[$i]="${OUTDIR}/.sampling.status"
        TRINITY_STATUS_LIST[$i]="${OUTDIR}/.trinity.status"

    done

done < "$PELIST"

TOTAL=${#SP_LIST[@]}

echo "==============================================="
echo "Found $TOTAL pending tasks."
echo "==============================================="

if [ "$TOTAL" -eq 0 ]; then
    echo "There are no pending tasks."
    exit 0
fi

# 2. Schedule subsampling and assembly.

NEXT_SAMPLE=0

while true; do

    # ------------------------------------------------
    # A. Start FASTQ subsampling jobs.
    # ------------------------------------------------

    while [ "$NEXT_SAMPLE" -lt "$TOTAL" ] && \
          [ "$SAMPLE_ACTIVE" -lt "$MAX_SAMPLE_JOBS" ]; do

        i=$NEXT_SAMPLE

        sp="${SP_LIST[$i]}"
        TYPE="${TYPE_LIST[$i]}"

        left="${LEFT_LIST[$i]}"
        right="${RIGHT_LIST[$i]}"

        sub_left="${SUB_LEFT_LIST[$i]}"
        sub_right="${SUB_RIGHT_LIST[$i]}"

        status_file="${SAMPLE_STATUS_LIST[$i]}"

        rm -f "$status_file" "${status_file}.tmp."*

        echo "[$(date '+%F %T')] Submitted sampling for ${sp}_${TYPE}"

        (
            set -o pipefail

            STATUS=0

            # Check if the subsampled FASTQs already exist.
            if [ ! -s "$sub_left" ]; then

                echo "[$(date '+%F %T')] Sampling ${sp}_${TYPE}"

                # Sample R1.
                seqtk sample -s100 "$left" "$READ_PAIRS" \
                    | gzip > "$sub_left" &
                PID1=$!

                # Sample R2.
                seqtk sample -s100 "$right" "$READ_PAIRS" \
                    | gzip > "$sub_right" &
                PID2=$!

                # Wait for R1 for the current library.
                wait "$PID1" || STATUS=1

                # Wait for R2 for the current library.
                wait "$PID2" || STATUS=1

            else
                echo "[$(date '+%F %T')] Using existing samples for ${sp}_${TYPE}"
            fi

            # Record the sampling status.
            printf '%s\n' "$STATUS" > "${status_file}.tmp.$$"
            mv "${status_file}.tmp.$$" "$status_file"

            exit "$STATUS"

        ) &

        SAMPLE_PIDS[$i]=$!

        SAMPLE_ACTIVE=$((SAMPLE_ACTIVE + 1))
        NEXT_SAMPLE=$((NEXT_SAMPLE + 1))

    done

    # ------------------------------------------------
    # B. Check for completed sampling jobs.
    # ------------------------------------------------

    for i in "${!SAMPLE_PIDS[@]}"; do

        status_file="${SAMPLE_STATUS_LIST[$i]}"

        if [ -s "$status_file" ]; then

            STATUS=$(cat "$status_file")

            wait "${SAMPLE_PIDS[$i]}" 2>/dev/null

            unset 'SAMPLE_PIDS[$i]'

            SAMPLE_ACTIVE=$((SAMPLE_ACTIVE - 1))

            sp="${SP_LIST[$i]}"
            TYPE="${TYPE_LIST[$i]}"

            if [ "$STATUS" -eq 0 ]; then

                echo "[$(date '+%F %T')] Sampling complete for ${sp}_${TYPE}"

                # Queue the library for Trinity assembly.
                READY_QUEUE+=("$i")

            else

                echo "[$(date '+%F %T')] Sampling failed for ${sp}_${TYPE}"

            fi

        fi

    done

    # ------------------------------------------------
    # C. Start Trinity assemblies.
    # ------------------------------------------------

    while [ "$READY_HEAD" -lt "${#READY_QUEUE[@]}" ] && \
          [ "$TRINITY_ACTIVE" -lt "$MAX_JOBS" ]; do

        i="${READY_QUEUE[$READY_HEAD]}"
        READY_HEAD=$((READY_HEAD + 1))

        sp="${SP_LIST[$i]}"
        TYPE="${TYPE_LIST[$i]}"

        sub_left="${SUB_LEFT_LIST[$i]}"
        sub_right="${SUB_RIGHT_LIST[$i]}"

        trinity_out="${TRINITY_OUT_LIST[$i]}"
        expected_fasta="${EXPECTED_FASTA_LIST[$i]}"

        OUTDIR="${OUTDIR_LIST[$i]}"
        status_file="${TRINITY_STATUS_LIST[$i]}"

        rm -f "$status_file" "${status_file}.tmp."*

        echo "[$(date '+%F %T')] Starting Trinity for ${sp}_${TYPE}"
        echo "Concurrent Trinity jobs: $((TRINITY_ACTIVE + 1))/$MAX_JOBS"

        (
            Trinity --seqType fq \
                    --max_memory "$MEM_PER_JOB" \
                    --left "$sub_left" \
                    --right "$sub_right" \
                    --CPU "$CPU_PER_JOB" \
                    --output "$trinity_out" \
                    --full_cleanup \
                    > "${OUTDIR}/trinity_assembly.log" 2>&1

            STATUS=$?

            if [ "$STATUS" -eq 0 ]; then
                echo "[$(date '+%F %T')] Assembly succeeded for ${sp}_${TYPE}"
            else
                echo "[$(date '+%F %T')] Assembly failed for ${sp}_${TYPE}; see the log."
            fi

            # Record the assembly status.
            printf '%s\n' "$STATUS" > "${status_file}.tmp.$$"
            mv "${status_file}.tmp.$$" "$status_file"

            exit "$STATUS"

        ) &

        TRINITY_PIDS[$i]=$!

        TRINITY_ACTIVE=$((TRINITY_ACTIVE + 1))

        sleep 1

    done

    # ------------------------------------------------
    # D. Check for finished assemblies.
    # ------------------------------------------------

    for i in "${!TRINITY_PIDS[@]}"; do

        status_file="${TRINITY_STATUS_LIST[$i]}"

        if [ -s "$status_file" ]; then

            STATUS=$(cat "$status_file")

            wait "${TRINITY_PIDS[$i]}" 2>/dev/null

            unset 'TRINITY_PIDS[$i]'

            TRINITY_ACTIVE=$((TRINITY_ACTIVE - 1))

            sp="${SP_LIST[$i]}"
            TYPE="${TYPE_LIST[$i]}"

            if [ "$STATUS" -eq 0 ]; then
                echo "[$(date '+%F %T')] Trinity finished for ${sp}_${TYPE}"
            else
                echo "[$(date '+%F %T')] Trinity failed for ${sp}_${TYPE}"
            fi

        fi

    done

    # ------------------------------------------------
    # E. Check if all jobs have finished.
    # ------------------------------------------------

    if [ "$NEXT_SAMPLE" -ge "$TOTAL" ] && \
       [ "$SAMPLE_ACTIVE" -eq 0 ] && \
       [ "$READY_HEAD" -ge "${#READY_QUEUE[@]}" ] && \
       [ "$TRINITY_ACTIVE" -eq 0 ]; then

        break
    fi

    # Poll the job status periodically.
    sleep 2

done

# 3. Report completion.

wait

echo "==============================================="
echo "All library-processing jobs have finished."
echo "Total jobs: $TOTAL"
echo "==============================================="
