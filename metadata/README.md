# Study metadata

The [phylogenomic taxon table](phylogenomics_taxa.tsv) records the taxonomy,
sequencing sources, roles and accessions used for the 32 manuscript taxa.
It links 28 CNCB BioSamples to their GSA submission names and records the
four downloaded NCBI SRA runs against their manuscript species names.
`study_label` gives `SBRA19` for the reference sample. Entries marked
`Outgroup` in the superfamily and family columns retain the manuscript's
group label.

The [sequencing run manifest](sequencing_runs.tsv) links the 28 study-generated
phylogenomic samples (`PRJCA073731`, `CRA050265`) and 101 population-genomic
samples (`PRJCA079808`, `CRA054202`) to paired FASTQ filenames and recorded MD5
values. The Experiment and Run sheets from the GSA exports were joined by
experiment accession (`CRX`) and matched to the existing manifest by BioProject
and BioSample name. All 129 entries have BioSample (`SAMC`), experiment (`CRX`)
and run (`CRR`) accessions. The exported FASTQ filenames and MD5 values match
the submission workbooks. The population export supplies the BioSample numbers.
Its organism and BioSample title fields remain blank in the manifest because the
exports do not provide these labels.

The manifest preserves the BioSample organism field and submission title.
Use the taxon table for the name used in the manuscript. FASTQ names follow the
Run sheet, including the `Pinnotheridae_sp` pair linked to `Ar_bon_cap`.
Nine transcriptome pairs carry `_processed` in the source filenames. Confirm
which raw reads were used when reconstructing preprocessing for those samples.

The sequencing manifest records one FASTQ pair or single-end FASTQ per row.
A sample can appear in multiple rows if it has multiple read sets.

| Field | What to enter |
| --- | --- |
| `project_accession` | CNCB BioProject for the study dataset, such as `PRJCA073731` or `PRJCA079808`. |
| `gsa_accession` | CNCB GSA dataset accession, such as `CRA050265` or `CRA054202`. |
| `sample_id` | Sample name from the GSA submission. |
| `species` | Organism label as listed in BioSample. |
| `biosample_accession` | BioSample accession, such as a `SAMC` identifier, when available. |
| `experiment_accession` | GSA experiment accession beginning with `CRX`, when available. |
| `run_accession` | Sequencing run accession from the archive, such as `CRR` for GSA or `SRR` for SRA, when available. |
| `library_type` | Library category used in the study, such as capture or transcriptome. |
| `read_layout` | `PE` for paired-end reads or `SE` for single-end reads. |
| `fastq_r1` | First mate or single-end FASTQ filename, or a stable archive URL for that file. |
| `fastq_r2` | Second mate filename or URL for `PE`. Leave this field empty for `SE`. |
| `biosample_title` | Title from the BioSample record, when available. |
| `fastq_r1_md5` | MD5 recorded for the first mate or single-end file in the submission. |
| `fastq_r2_md5` | MD5 recorded for the second mate in the submission, where applicable. |

A sequencing archive export can supply the run accessions, layouts and FASTQ
fields. Match its records to the sample IDs and library categories used in the
analysis. Use archive URLs or filenames without personal directory paths.

Prepare separate PE and SE input lists for the reference read preprocessing
step. The first whitespace-delimited field of each list is the SRA accession
or the local FASTQ identifier. Use the four SRA accessions in the taxon table
to look up their library layouts. ORP accepts a list with one processed PE
sample ID per line.

Keep population mappings and taxon mappings with the dataset that consumes
them. Population `pop.map` files have two whitespace-delimited columns giving
sample ID and population. The phylter species-code CSV requires
`Abbreviation`, `subphylum` and `order`. Publish sampling coordinates only at
the resolution approved for release by the study team.
