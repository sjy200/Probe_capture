#!/usr/bin/env bash
# Dispatch repeated QuIBL jobs with a configurable clade set and concurrency.
set -euo pipefail
shopt -s nullglob

clade_root="${1:-.}"
concurrency="${2:-10}"
clades=(Clade{2..6})
if (($# > 2)); then
    clades=("${@:3}")
fi

if [[ ! "$concurrency" =~ ^[1-9][0-9]*$ ]]; then
    printf 'Concurrency must be a positive integer.\n' >&2
    exit 2
fi

for clade in "${clades[@]}"; do
    for job_dir in "$clade_root/$clade/bootstrap_repeats"/*/; do
        (
            cd "$job_dir"
            jobs=(bootstrap_*.sh)
            if (("${#jobs[@]}" > 0)); then
                printf '%s\0' "${jobs[@]}" | xargs -0 -n 1 -P "$concurrency" bash
            fi
        )
    done
done
