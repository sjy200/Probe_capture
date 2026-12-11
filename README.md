# Probe capture, phylogenomics and population genetics in crabs

This repository contains the analyses used to evaluate a probe-capture
dataset, infer relationships among crab lineages, and characterize
population genetic structure. The study compares locus recovery and
on-target rates across libraries, examines how genetic distance,
sequencing yield and reference-gene expression relate to capture
performance, estimates phylogenetic relationships and divergence times,
and tests evidence for incomplete lineage sorting and introgression.

## Repository layout

```text
script_github/
├── README.md
├── .gitattributes
├── .gitignore
├── 01_sampling_map/                    # Sampling locations and basemaps
├── 03_exome_reference/                 # Read QC, transcriptome assembly and ORFs
├── 04_contig_assembly_and_orthology/   # Reciprocal BLAST and AliBaSeq recovery
├── 05_capture_efficiency/             # Paired capture, recovery and expression
├── 06_phylogenetic_analysis/           # Alignments, gene trees and concatenated analyses
├── 07_divergence_time_estimation/      # PAML controls and calibrations
├── 08_phylogenetic_networks/           # Quartet CFs and SNaQ networks
├── 09_ils_and_introgression/          # MSCquartets and QuIBL
├── 10-11_population_genetics/         # Variant processing, statistics and plots
├── docs/
│   ├── figure_table_manifest.tsv
│   └── quibl_workflow.md
├── environments/
│   ├── README.md
│   └── requirements.txt
└── metadata/
    ├── README.md
    ├── phylogenomics_taxa.tsv
    └── sequencing_runs.tsv
```

The numbering follows the Methods sections. Section 2.2 has no analysis script.

## Environment and execution

Use Bash and GNU command-line tools on Linux. The `.sbatch` files use Slurm
and environment modules. Activate the tool-specific environment for each
stage and run each analysis in a writable work directory. The
[environment guide](environments/README.md) lists package and executable
requirements and versions identifiable from the source.

```bash
export REPO="$(pwd -P)"  # Run from the repository root.
```

Run the stage commands below from writable work directories. Stage or
generate the named inputs in those directories before invoking a script,
or supply their documented paths.

## Data and configuration

The study uses CNCB GSA datasets `CRA050265` (`PRJCA073731`) and
`CRA054202` (`PRJCA079808`). The
[phylogenomic taxon table](metadata/phylogenomics_taxa.tsv) maps the 32
manuscript taxa and includes four external SRA runs. The
[sequencing run manifest](metadata/sequencing_runs.tsv) records the
BioSample, experiment and run accessions, paired FASTQ filenames and
recorded checksums for 28 phylogenomic and 101 population-genomic
samples. See the [metadata guide](metadata/README.md) for details.

Generate alignments, partition definitions, trees and variant calls from
the study data, then stage them for the downstream commands. The stages
below identify the expected filenames and explain where to place them.
For MCMCtree, apply the documented fossil calibrations to the inferred
dating topology before running the controls.

## Running the analyses

### 2.1 Sampling map

From a writable directory containing `map.csv`, run
`Rscript "$REPO/01_sampling_map/plot_sampling_map.R"`. The CSV
requires `ID` and longitude and latitude columns with names beginning
with `long` and `lat`. Use `SAMPLING_MAP_DIR` to select another
directory and `MAP_CACHE_DIR` to select the basemap cache. The script
prints the map. Saving the displayed figure requires the intended
format and export settings.

### 2.3 Exome reference

```bash
bash "$REPO/03_exome_reference/preprocess_reads.sh" PE_List.txt SE_List.txt local_fastqs
sbatch "$REPO/03_exome_reference/assemble_transcriptomes_orp.sbatch" PElist
bash "$REPO/03_exome_reference/extract_and_deduplicate_orfs.sh"
```

Run preprocessing on staged copies. It appends local sample IDs to the
lists and moves FASTQs into sample directories. Set `TRIMMOMATIC_DIR`,
`TRIMMOMATIC_ADAPTER`, `KRAKEN2_DB` and `QC_BAR_GRAPH_R` for the
original program directory, adapter FASTA, contamination database and
report helper. ORP uses `ORP_IMAGE` (default `ORP.sif`) and
`ORP_DATA_DIR` (default `assembly/`) and expects processed reads
under each sample ID. Stage the ORP transcriptome FASTAs together
before ORF extraction.

### 2.4 Orthology

```bash
bash "$REPO/04_contig_assembly_and_orthology/build_reference_self_hits.sh"
bash "$REPO/04_contig_assembly_and_orthology/run_reciprocal_tblastx.sh"
bash "$REPO/04_contig_assembly_and_orthology/extract_orthologs_alibaseq.sh"
```

The first step uses `ALIBASEQ_SELF_REFERENCE` (default `ref.fasta`)
and writes `ref_vs_ref.blast` under `ALIBASEQ_SELF_BLAST_DIR`
(default `refblast/`). Reciprocal tBLASTx uses `ORTHOLOGY_REFERENCE`
(default `SBRA19_fixed.fasta`) and `ORTHOLOGY_CONTIG_DIR`
(default `contigs/`) and writes to `ORTHOLOGY_OUTPUT_DIR`
(default `alibaseq_work/`). The source references have different
basenames. Stage the references documented for each BLAST step.

AliBaSeq reads both BLAST result directories under `ALIBASEQ_HIT_DIR`,
the self-hit table from `ALIBASEQ_SELF_HITS`, and the ORP FASTA
directory `ALIBASEQ_TARGET_FASTAS` (default `fasta_ORP/`). Set
`ALIBASEQ_PY` to the Python 2 program path. If the original results
used a separately staged `refblast_new/ref_vs_ref.blast`, pass that
exact file. Outputs go to `ALIBASEQ_OUTPUT_DIR`
(default `alibaseq_result_cap_vs_no/`). Input capture contig assembly
and matching reference identifiers must be verified separately.

### 2.5 Capture efficiency

```bash
bash "$REPO/05_capture_efficiency/subsample_and_assemble_libraries.sh"
KALLISTO_INDEX="$PWD/SBRA19.idx" bash "$REPO/05_capture_efficiency/quantify_subsampled_libraries.sh"
bash "$REPO/05_capture_efficiency/summarize_on_target_rates.sh"
Rscript "$REPO/05_capture_efficiency/analyze_paired_capture_enrichment.R"

Rscript "$REPO/05_capture_efficiency/plot_species_capture_metrics.R"
Rscript "$REPO/05_capture_efficiency/calculate_k80_distances.R"
Rscript "$REPO/05_capture_efficiency/analyze_distance_vs_capture_metrics.R"
Rscript "$REPO/05_capture_efficiency/analyze_library_size_vs_capture_metrics.R"

REFERENCE_READ_1=cDNA_R1.fastq.gz REFERENCE_READ_2=cDNA_R2.fastq.gz \
    bash "$REPO/05_capture_efficiency/quantify_reference_expression_salmon.sh"
bash "$REPO/05_capture_efficiency/summarize_locus_recovery.sh"
Rscript "$REPO/05_capture_efficiency/analyze_expression_vs_recovery.R" expression_vs_recovery.txt
```

Specify `CAPTURE_PE_LIST`, `CAPTURED_READ_DIR` and
`UNCAPTURED_READ_DIR` for the matched libraries. FASTQs are grouped
under sample directories with `_processed_1.fastq.gz` and
`_processed_2.fastq.gz` suffixes. Scripts share
`subsample_trinity_test/kallisto_on_target/` under the working
directory by default. Use `CAPTURE_SUBSAMPLE_DIR`,
`KALLISTO_OUTPUT_DIR` and `ON_TARGET_SUMMARY` when the layout differs.
By default, the quantification wrapper stages
`kallisto_indexes/SBRA19.idx` in its output directory. Set
`KALLISTO_INDEX_DIR` to change the source directory or set
`KALLISTO_INDEX` to use the full path to the study's `SBRA19.idx` directly.

Stage `filteredfasta_sequence_counts.csv` and `all_stat.csv` for the
related plots. Place the study's external sequential `FcC_supermatrix.phy`
in the working directory for `calculate_k80_distances.R`.
The all-species table needs `species`, `Gene_Recovery_Rate` and
`On_Target_Rate`. The library-size table needs `Data_Source`,
`Total_Data_Size_GB` and the two capture metrics. The K80 plot needs
the generated `genetic_distance_K80.csv`.

Salmon requires `SBRA19.contigs.fasta`. Locus recovery uses
`Probe_nocapture_sp.list` and `RECOVERY_FASTA_DIR` (default
`alibaseq_result_cap_vs_no/`). The expression R script expects a TSV
with `locus`, `TPM`, `recovered_species` and `recovery_rate`.
The original TPM-to-locus join is needed to generate that TSV from the
Salmon and recovery outputs.

### 2.6 Phylogenetic analysis

```bash
bash "$REPO/06_phylogenetic_analysis/align_and_trim_loci_mafft.sh"
sbatch "$REPO/06_phylogenetic_analysis/align_coding_sequences_macse.sbatch"
bash "$REPO/06_phylogenetic_analysis/infer_gene_trees_iqtree.sh" locus_alignments gene_tree_project
Rscript "$REPO/06_phylogenetic_analysis/filter_gene_tree_outliers_phylter.R" phylter_inputs spcode.csv
Rscript "$REPO/06_phylogenetic_analysis/plot_gene_occupancy.R"
```

The MAFFT branch takes `selected*.fas` under
`LOCUS_ROOT/select_genes_32sp/`. The MACSE branch takes per-locus
coding FASTAs from `MACSE_INPUT_DIR`, uses `MACSE_JAR` and sources
`CONDA_SH` before activating the original `seqkit` environment.
Use the manuscript's chosen alignment branch for each downstream
analysis. IQ-TREE reads `*.fas`, so stage the intended files under
that suffix where necessary. IQ-TREE writes `input.tree` and `input.fasta`
under one directory per locus. Stage trees and alignments with matching locus
stems as `.tree` and `.fas` for phylter. Provide the species-code CSV and
set `OCCUPANCY_FASTA_DIR` to the locus set used for the occupancy figure.
The locus selection, concatenation and concordance examples in the MAFFT
wrapper are recorded as comments.

For the ExaBayes DNA analysis, the 545 DNA partitions cover all 288,577
columns of the study's 32-taxon alignment. The same PHYLIP file is used
by PAML. Set `ALIGNMENT_INPUT_DIR` to the absolute path of the directory
containing the two external study files listed below, and set `EXABAYES_BIN`
to the absolute path to the executable. Run from a fresh working directory.
The Slurm job requests 27 tasks and launches the 27 MPI ranks used in the study.

```bash
phylo="$REPO/06_phylogenetic_analysis"
: "${ALIGNMENT_INPUT_DIR:?Set ALIGNMENT_INPUT_DIR to the study input directory}"
ln -s "$ALIGNMENT_INPUT_DIR/FcC_supermatrix.phy" .
ln -s "$ALIGNMENT_INPUT_DIR/FcC_supermatrix_partition_re.txt" "$phylo/config.nex" .
sbatch "$phylo/infer_bayesian_tree_exabayes.sbatch" "$EXABAYES_BIN"
```

**Figure 6.** Generate the DNA and amino-acid Bayesian, maximum-likelihood
and ASTRAL trees first. Put the six inputs named at the top of
[plot_all_6_trees.R](06_phylogenetic_analysis/plot_all_6_trees.R) in a
writable work directory. Supply `species_list.xlsx` with columns
`species`, `family` and `superfamily`. Alternatively, set
`FIG6_TAXONOMY` to a TSV with those columns and species names that match
the tree tips after the script's name normalization.

From that work directory, open interactive R, set `REPO` in the R
environment and run:

```r
source(file.path(Sys.getenv("REPO"), "06_phylogenetic_analysis", "plot_all_6_trees.R"))
```

Select the study's rooting branch in each of the six interactive tree
plots. The script saves `6trees_combined_phylo_tree.pdf` and
`6trees_combined_phylo_tree.jpg`. The DNA Bayesian tree is the base
topology for the six support tiles.

### 2.7 Divergence time estimation

See the [PAML guide](07_divergence_time_estimation/README.md)
for the `usedata = 3` and `usedata = 2` commands, file handoff,
and auxiliary BASEML run.

### 2.8 Phylogenetic networks

Assemble `all.treefile` with one Newick tree per selected locus using
the gene-tree workflow above, the manuscript locus set and the original
tip labels. Infer the corresponding `ASTRAL-pro3.treefile` from those
gene trees. Place both files in `STUDY_TREE_DIR`, an absolute path.
The gene-tree input used in the study contained 3,131 trees for ten taxa.
Keep the same tip labels in both files.

```bash
: "${STUDY_TREE_DIR:?Set STUDY_TREE_DIR to the generated tree directory}"
julia "$REPO/08_phylogenetic_networks/calculate_quartet_concordance_factors.jl" "$STUDY_TREE_DIR/all.treefile"
julia "$REPO/08_phylogenetic_networks/infer_phylogenetic_networks_snaq.jl" "$STUDY_TREE_DIR/ASTRAL-pro3.treefile"
```

Run both commands from the same work directory, where the second reads
the generated `tableCF.csv`. The starting topology includes
`Ovalipes_punctatus.ORP` and `Liagore_rubromaculata.ORP`. The original
network output uses `Ovalipes_punctatus.ORP` as its rooting label.

### 2.9 ILS and introgression

```bash
: "${STUDY_TREE_DIR:?Set STUDY_TREE_DIR to the generated tree directory}"
ils="$REPO/09_ils_and_introgression"
Rscript "$ils/test_quartet_concordance.R" "$STUDY_TREE_DIR/ASTRAL-pro3.treefile" "$STUDY_TREE_DIR/all.treefile"
```

The [QuIBL workflow](docs/quibl_workflow.md) gives the commands for the
full tree set and the six specified triplets. It covers tree preparation,
full clade runs, repeated subsampling, and the separate plot commands.

### 2.10–2.11 Population genetics

```bash
pop="$REPO/10-11_population_genetics"
sbatch "$pop/filter_and_merge_callable_sites.sbatch"
# Wait for the job to finish and stage the original study BEDs before extraction.
python3 "$pop/extract_vcfs_by_region.py"
bash "$pop/subset_vcfs_to_reference_samples.sh"
sbatch "$pop/run_population_genetic_analyses.sbatch"
Rscript "$pop/estimate_pairwise_fst_stampp.R"
Rscript "$pop/run_dapc.R"
Rscript "$pop/plot_population_structure_panels.R" /path/to/result_set
```

The main-text population results use the all-sites VCF workflow.
Set `SUPERCONTIG_REFERENCE`, `BAM_LIST` and `PIPELINE_TMPDIR`
as needed. The wrapper starts at step 5 and requires the indexed
BAMs and the study's `variants_balanced.vcf.gz` and
`SNPs_stringent.recode.vcf` (plain or BGZF-compressed) in the run
directory. Stage `variants_raw.vcf.gz` and `variants_temp.vcf.gz`
for the historical summary counts. Steps 1–4, including the call to
`regenotype_heterozygotes_by_allele_balance.py`, are recorded as
comments in the wrapper. The active steps produce
`final_filtered.vcf.gz` and `callable_regions.bed`.

To reproduce the manuscript's region-specific results, stage the original
`exon.sorted.bed`, `intron.sorted.bed` and `4d.sorted.bed` in `regions25/`
and use the study's `callable_regions.bed` with `final_filtered.vcf.gz`.
Stage the original `non4d.sorted.bed` if reproducing that optional
extraction. The extractor skips any missing BED. Use `FILTERED_VCF`,
`REGION_BED_DIR` and `CALLABLE_BED` to select other paths. The sample
subsetter uses `REFERENCE_SAMPLE_VCF` and `INPUT_VCF_DIR`.

To generate new masks, run the region-mask job in a separate work directory
to keep the original BEDs intact.

```bash
REGION_CLASSIFIER="$pop/classify_supercontig_regions.py" sbatch "$pop/build_and_sort_region_masks.sbatch"
```

The job aligns `REFERENCE_PROTEINS` (protein FASTA) to
`SUPERCONTIG_REFERENCE` (nucleotide FASTA) using miniprot. Use the same
supercontig reference for the all-sites VCF and confirm that their contig IDs
agree. The classifier converts the PAF protein CIGAR to zero-based,
half-open genomic intervals on both strands. The wrapper writes
`exon.sorted.bed`, `intron.sorted.bed`, `4d.sorted.bed` and
`non4d.sorted.bed` in `regions25/`. Compare regenerated masks against the
original BEDs before using them to reproduce manuscript estimates.

The population wrapper uses `VCF_FILE`, `POP_MAP`,
`SAMPLE_RENAME_FILE`, `RENAME_MAP` and `FASTSTRUCTURE_HOME`.
Use an absolute fastStructure path because the script changes
directory for each stage. Set `FST_VCF` and `FST_OUTPUT_DIR` for
StAMPP. Set `DAPC_VCF` and `GGDAPC_SCRIPT` for DAPC. Use
`POP_MAP` for both scripts as appropriate to their datasets. The
four-panel plot expects the result subdirectories documented in its
configuration, and optionally accepts several result roots. Use
`mkdir -p "$FST_OUTPUT_DIR"` before running StAMPP when setting
an explicit output directory.

The [STRUCTURE run guide](10-11_population_genetics/structure/README.md)
documents the shared console STRUCTURE array and the bundled parameters
for the supplementary supercontig analysis.

## Figures and tables

The [figure and table manifest](docs/figure_table_manifest.tsv) links
plots and statistics to their source scripts and generated filenames.
Run the relevant upstream analyses or stage the corresponding
paper-result inputs, then invoke the listed script from its analysis
work directory. For a light-weight population-plot layout check,
`plot_population_structure_panels.R --demo` uses synthetic inputs.
The manifest identifies final assembly and statistical steps for which a
script is unavailable.

## Release information

Obtain third-party tools such as STRUCTURE and QuIBL under their own terms.

For manuscript review, provide access to the analysis code, data and metadata.
Archive a fixed version of the code and documentation in Zenodo, Dryad or a
similar preservation repository and cite its permanent record in the manuscript's
data accessibility statement. Include the permanent links to supporting datasets
in the statement when the manuscript is accepted. [Molecular Ecology Resources author guidelines](https://onlinelibrary.wiley.com/page/journal/17550998/homepage/forauthors.html)
