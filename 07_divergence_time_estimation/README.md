# Divergence time estimation

Prepare the study's 32-taxon nucleotide PHYLIP alignment as
`FcC_supermatrix.phy`. The study alignment has 288,577 positions. From
the rooted dating topology, prepare `fossil.tree` in PAML format with
the header `32 1`, matching all tip names to the alignment.

Attach the following calibration labels to the most recent common ancestor
of each pair of named tips. Preserve the calibration labels as shown and use
the study's time units.

| Tip 1 | Tip 2 | Calibration label |
| --- | --- | --- |
| `Ocypode_ceratophthalmus.ORP` | `Tubuca_acuta.contigs` | `'>.1382<1.009'` |
| `Pinnotheridae_sp.contigs` | `Ocypode_ceratophthalmus.ORP` | `'>.187<1.009'` |
| `Macrophthalmus_abbreviatus.ORP` | `Chasmagnathus_convexus.ORP` | `'>.48<1.009'` |
| `Grapsus_albolineatus.contigs` | `Plagusia_squamosa.ORP` | `'>.127<1.009'` |
| `Grapsus_albolineatus.contigs` | `SBRA19.contigs` | `'>.23<1.009'` |
| `Anomalifrons_lightana.contigs` | `Ovalipes_punctatus.ORP` | `'>1.52,<1.77'` |

| Configuration | Role | Inputs and outputs |
| --- | --- | --- |
| `01_mcmctree_generate_bv.ctl` | `usedata = 3` supplies the branch-length, gradient and Hessian information for the approximate likelihood. The control specifies one nucleotide dataset with `model = 7`, `alpha = 0.5` and `ncatG = 5`. | Reads the external alignment and the fossil tree. Produces `out.BV` and a stage-specific text report. |
| `02_mcmctree_estimate_divergence_times.ctl` | `usedata = 2` applies the approximation, with correlated rates (`clock = 3`), the supplied calibrations and priors, a burn-in of 500,000, a sampling interval of 5,000 and 20,000 retained samples. | Reads the same alignment and tree plus `in.BV`. Produces a dated tree, an MCMC sample file and a stage-specific text report. |
| `baseml_global_clock.ctl` | The archived auxiliary global-clock nucleotide analysis uses REV/GTR with the original settings. | Requires the external alignment and a separately rooted `rooted_new_treefile.tree`, which is unavailable here. It writes `32sp.txt`. The derivation of the MCMCtree rate prior from this analysis remains unverified. |

All original scientific parameter values are retained, including
`seed = -1` and the fallback `RootAge = <5.0` constraint. Under
`usedata = 2` the substitution model derives from the calculation
represented by the supplied `in.BV`.
[PAML MCMCtree documentation](https://github.com/abacus-gene/paml/wiki/MCMCtree)

## File handoff

The following commands illustrate reproduction. Both stages can be
computationally intensive. Do not submit them as a quick installation
test. Set `ALIGNMENT_INPUT_DIR` to the absolute path of the directory
containing both prepared inputs. Use independent working directories for
replicate chains.

```bash
mkdir -p "$REPO/work/dating/bv" "$REPO/work/dating/chain"
dating="$REPO/07_divergence_time_estimation"
: "${ALIGNMENT_INPUT_DIR:?Set ALIGNMENT_INPUT_DIR to the study input directory}"

cd "$REPO/work/dating/bv"
ln -s "$ALIGNMENT_INPUT_DIR/FcC_supermatrix.phy" "$ALIGNMENT_INPUT_DIR/fossil.tree" .
mcmctree "$dating/01_mcmctree_generate_bv.ctl"

cd "$REPO/work/dating/chain"
ln -s "$ALIGNMENT_INPUT_DIR/FcC_supermatrix.phy" "$ALIGNMENT_INPUT_DIR/fossil.tree" .
cp ../bv/out.BV in.BV
mcmctree "$dating/02_mcmctree_estimate_divergence_times.ctl"
```

The expected run directories, input basenames and report filenames
permit `out.BV`, `in.BV`, chain files and logs to remain outside the
tracked analysis directories. Record the PAML version, independent chain
settings, convergence diagnostics and any date-plot post-processing
when comparing with the manuscript.
