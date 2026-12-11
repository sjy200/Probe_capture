#!/usr/bin/env bash
#SBATCH -p blade
#SBATCH -J supercontigs_filter
#SBATCH -n 1
#SBATCH --mem=2G
#SBATCH --array=1-50
#SBATCH -o outfile/logs/array_%a.log

# Run one STRUCTURE replicate with the settings for this array task.
set -euo pipefail

if [[ -n ${CONDA_SH:-} ]]; then
    source "$CONDA_SH"
    conda activate "${STRUCTURE_CONDA_ENV:-fastStructure}"
fi

structure_exec="${STRUCTURE_EXEC:-structure}"
config_dir="${STRUCTURE_CONFIG_DIR:-.}"
input_file="${STRUCTURE_INPUT:-structure_supercontigs.recode.strct_in}"
output_dir="${STRUCTURE_OUTPUT_DIR:-outfile}"
log_dir="$output_dir/logs"
task_id="${SLURM_ARRAY_TASK_ID:?Submit the STRUCTURE job as a Slurm array}"

k_start=1
replicates_per_k=10
k=$(( (task_id - 1) / replicates_per_k + k_start ))
replicate=$(( (task_id - 1) % replicates_per_k + 1 ))
seed=$(( 1000000 + task_id * 1234 ))

mkdir -p "$log_dir"
output_prefix="$output_dir/QC_structure_K${k}_rep${replicate}"
task_log="$log_dir/QC_structure_K${k}_rep${replicate}.log"
temp_mainparams=$(mktemp "$output_dir/mainparams_task_${task_id}.XXXXXX")

awk -v k="$k" -v output="$output_prefix" '
    $1 == "#define" && $2 == "MAXPOPS" { print "#define MAXPOPS " k; next }
    $1 == "#define" && $2 == "OUTFILE" { print "#define OUTFILE " output; next }
    { print }
' "$config_dir/mainparams" > "$temp_mainparams"

printf 'Task %s | K=%s | replicate=%s | seed=%s\n' "$task_id" "$k" "$replicate" "$seed"
if "$structure_exec" -m "$temp_mainparams" -e "$config_dir/extraparams" \
    -i "$input_file" -o "$output_prefix.out" -D "$seed" > "$task_log" 2>&1; then
    rm -f -- "$temp_mainparams"
else
    printf 'Task %s failed. See %s and %s.\n' "$task_id" "$task_log" "$temp_mainparams" >&2
    exit 1
fi
