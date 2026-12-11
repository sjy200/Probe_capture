# QuIBL analysis

The full and clade-level analyses start from the study's set of 3,131 gene
trees. Generate `all.treefile` as described in the [main workflow](../README.md#28-phylogenetic-networks)
and set `STUDY_TREE_DIR` to its directory. Use separate work directories
for both branches.
Set `QUIBL_PY` to the executable Python source path and, if needed,
`QUIBL_PYTHON` to the interpreter for the installed QuIBL release.
The study used the `exonerate` Conda environment.

## Full tree set

Run from a clean directory with a copy or symlink of the original
`all.treefile`, keeping its original species labels. The supplied
configuration uses `Liagore_rubromaculata.ORP` as the outgroup,
100 cores and `testOut.csv` as output.

```bash
ils="$REPO/09_ils_and_introgression"
: "${STUDY_TREE_DIR:?Set STUDY_TREE_DIR to the generated tree directory}"
export QUIBL_PY=/path/to/QuIBL.py
ln -s "$STUDY_TREE_DIR/all.treefile" .
"${QUIBL_PYTHON:-python}" "$QUIBL_PY" "$ils/quibl_config.txt"
Rscript "$ils/plot_quibl_results.R" --delta-bic
```

The last command generates `Delta_BIC_density_plot.jpg` for Figure 8c.

## Specified triplets

```bash
Rscript "$ils/prepare_quibl_trees.R" "$STUDY_TREE_DIR/all.treefile" rooted_cleaned.treefile
bash "$ils/prepare_quibl_clades.sh" rooted_cleaned.treefile .
bash "$ils/run_quibl_full_tree_sets.sh" .
```

The tree preparation script replaces underscores with hyphens, strips the
`.ORP` and `.contigs` suffixes, prunes `Liagore-rubromaculata`,
roots on `Ovalipes-punctatus`, and removes internal node labels.
`quibl_clades.tsv` records the six specified ingroup triplets. The
launcher uses one Newick tree set per clade, the same outgroup and
eight cores per job. It writes `CladeN_Out.csv` and `QUIBL.log` in
each clade directory.

## Repeated subsampling

For each clade, run the existing job generator from that clade's
directory. The generator takes 800 trees without replacement when a set
contains more than 3,000 trees and makes 100 replicates. Shorter sets
receive a single full-tree job. The original code does not set a
random seed.

```bash
for clade in Clade{1..6}; do
    (
        cd "$clade"
        python3 "$ils/prepare_quibl_subsampling_jobs.py" . Ovalipes-punctatus
    )
done
# This reproduces the supplied Clade1 repeated-job scheduling example.
bash "$ils/run_quibl_jobs.sh" . 70 Clade1
# The launcher also accepts other explicit clade names.
bash "$ils/run_quibl_jobs.sh" . 10 Clade2 Clade3 Clade4 Clade5 Clade6
```

The first scheduling example uses the effective `-P 70` from the
study command. Choose concurrency to match the computing allocation.
Each repeated QuIBL job is configured for up to ten cores. To execute
a single full-set job produced by the generator, invoke `bootstrap.sh`
from its generated job directory.

The author notes describe merging results before generating the
heatmap (Figure 8b). The consolidation, replicate selection and label
mapping rules are not specified in those notes. The retained heatmap
entry point is `Rscript "$ils/plot_quibl_results.R" --heatmap`.
Its input names are documented in the script for use with the derived
outputs. The density panel runs directly from the full-tree output.
