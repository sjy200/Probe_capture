#!/bin/bash
#SBATCH -p gpu
#SBATCH -c 32
#SBATCH --mem=240G
#SBATCH -o ORP_%x_%j.log

# Usage: sbatch assemble_transcriptomes_orp.sbatch PElist
# The PE list contains one species identifier per line.
# SBRA19
# SBRA20
# ...

module load apptainer

# Configuration
ORP_SIF="$(realpath -m -- "${ORP_IMAGE:-ORP.sif}")"
ORP_PATH="/home/orp/Oyster_River_Protocol"  # ORP installation path inside the container.
DATA_DIR="$(realpath -m -- "${ORP_DATA_DIR:-assembly}")"

CPU=32
MEM=240
TPM_FILT=0.1
STRAND=RF

# Validate command-line arguments.
if [ $# -ne 1 ]; then
    echo "Usage: $0 PElist"
    exit 1
fi

PE_LIST="$1"

# Process the species in the PE list.
while read -r species; do
    [ -z "$species" ] && continue

    SPECIES_DIR="${DATA_DIR}/${species}"
    READ1="${SPECIES_DIR}/${species}_processed_1.fastq.gz"
    READ2="${SPECIES_DIR}/${species}_processed_2.fastq.gz"

    # Check the species directory.
    if [ ! -d "$SPECIES_DIR" ]; then
        echo "Directory $SPECIES_DIR does not exist, skipping $species"
        continue
    fi

    # Check the paired-end FASTQ files.
    if [ ! -f "$READ1" ] || [ ! -f "$READ2" ]; then
        echo "Missing reads for $species, skipping"
        continue
    fi

    cd "$SPECIES_DIR" || { echo "Cannot cd to $SPECIES_DIR"; continue; }

    echo "========== Start ORP assembly for $species at $(date) =========="

    # Run ORP in the container.
    apptainer exec "$ORP_SIF" bash -c "
        source $ORP_PATH/software/anaconda/install/etc/profile.d/conda.sh && \
        conda activate orp && \
        $ORP_PATH/oyster.mk main \
            STRAND=$STRAND \
            TPM_FILT=$TPM_FILT \
            MEM=$MEM \
            CPU=$CPU \
            READ1=$READ1 \
            READ2=$READ2 \
            RUNOUT=$species \
        > ${species}.orp.log 2>&1
    "

    echo "========== Finished ORP assembly for $species at $(date) =========="

done < "$PE_LIST"

echo "All assemblies finished."
