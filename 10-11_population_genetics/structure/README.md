# STRUCTURE runs

This directory contains the study-supplied STRUCTURE console launcher
and both parameter files. Install the original STRUCTURE console version
and set `STRUCTURE_EXEC` to that executable. The supplied launch
script activates the `fastStructure` Conda environment before invoking
the STRUCTURE executable. To use that environment, set `CONDA_SH` and,
if needed, `STRUCTURE_CONDA_ENV`. The original STRUCTURE executable
version was not specified. [STRUCTURE documentation](https://web.stanford.edu/group/pritchardlab/structure.html)

Run from a writable work directory. Slurm opens the job logs before the
script starts, so create the log directory before submitting the array.

```bash
export STRUCTURE_CONFIG_DIR="$REPO/10-11_population_genetics/structure"
export STRUCTURE_INPUT="$PWD/structure_supercontigs.recode.strct_in"
mkdir -p outfile/logs
sbatch "$STRUCTURE_CONFIG_DIR/run_structure.sbatch"
```

The default output directory is `outfile/`. If overriding
`STRUCTURE_OUTPUT_DIR`, create its log directory before submission
and set the Slurm `--output` path accordingly.

The array runs ten replicates for each K from 1 to 5. It uses the
original task seed rule `1000000 + 1234 * SLURM_ARRAY_TASK_ID`.
The files retain the supplied model and priors, 250,000 burn-in
iterations and 1,000,000 sampling iterations. The input specified
by the supplied parameter file is diploid, with 74 individuals,
14,389 loci, one row per individual, individual and population IDs,
and -9 as the missing-data code.

The bundled parameters describe the supplementary supercontig analysis.
For the main-text run, use the same launcher with `STRUCTURE_INPUT`
and `STRUCTURE_CONFIG_DIR` pointing to the corresponding input file
and parameter directory.
