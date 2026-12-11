#!/usr/bin/env bash
# Launch one full-tree QuIBL job for each clade.
set -euo pipefail
shopt -s nullglob

program="${QUIBL_PY:?Set QUIBL_PY to the absolute path of QuIBL.py}"
python_exec="${QUIBL_PYTHON:-python}"
clade_root=$(cd -- "${1:-.}" && pwd)

for clade in Clade{1..6}; do
    clade_dir="$clade_root/$clade"
    trees=("$clade_dir"/*.newick)
    if ((${#trees[@]} == 0)); then
        printf 'Skipping %s: no .newick input.\n' "$clade" >&2
        continue
    fi
    cat > "$clade_dir/QuIBL_input.txt" <<EOF
[Input]
treefile: ${trees[0]}
numdistributions: 2
likelihoodthresh: 0.01
numsteps: 50
gradascentscalar: 0.5
totaloutgroup: Ovalipes-punctatus
multiproc: True
maxcores: 8

[Output]
OutputPath: $clade_dir/${clade}_Out.csv
EOF
    (
        cd "$clade_dir"
        nohup "$python_exec" "$program" QuIBL_input.txt > QUIBL.log 2>&1 &
        printf 'Started %s (PID %s)\n' "$clade" "$!"
    )
done
