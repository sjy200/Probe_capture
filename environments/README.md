# Analysis environments

Use Linux with Bash, GNU coreutils, GNU Parallel and a Slurm installation
where relevant. Scripts with `module load` require the corresponding
cluster modules or equivalent locally available commands. Review
`#SBATCH` directives for the local scheduler. Set `CONDA_SH` to the
initialization script where Conda is sourced and `POPGEN_CONDA_ENV`
to the environment used for the population-genetics jobs.

| Stage | Software and packages |
| --- | --- |
| Sampling map | R, tidyverse, sf, ggspatial, geodata and patchwork. The spatial stack may require GDAL, GEOS and PROJ. |
| Read QC and transcriptomes | SRA Toolkit through parallel-fastq-dump, FastQC, Java, Trimmomatic 0.39 as indicated by the original path, Kraken2, pairfq, MultiQC, Rscript, GNU awk and grep, bc and the Perl-compatible `rename` command. ORP uses Apptainer and the original `ORP.sif` environment. ORF extraction uses TransDecoder and CD-HIT. |
| Orthology | BLAST+ `makeblastdb`, `blastn`, `tblastx` and AliBaSeq in Python 2. |
| Capture efficiency | seqtk, Trinity, kallisto, Salmon, GNU grep, bc and `column`. R packages include ggplot2, dplyr, tidyr, stringr, readr, scales, ggpubr, patchwork, ape and ragg. The paired plot expects a Cairo-capable R graphics setup and uses Arial in its theme. |
| Phylogenetic trees | MAFFT, trimAl, IQ-TREE 3, ASTRAL-Pro3, Java and MACSE v2.07. The original Slurm script names the `seqkit` Conda environment. The disabled historical commands reference SeqKit, Perl and FASconCAT-G v1.06.1. phylter analysis uses phylter, ape, treeio, seqinr and phangorn. ExaBayes uses MPI through MPICH. Figure 6 uses interactive R with ggtree, treeio, ape, stringr, phytools, ggplot2, dplyr and readxl. |
| Divergence time | PAML executables `mcmctree` and `baseml`. Record the actual PAML build and chain metadata for the manuscript run. |
| SNaQ | Julia, CSV and the PhyloNetworks API that exports `snaq!`, `readTopology`, `readTableCF` and `writeTableCF`. Pin the original package generation. Later PhyloNetworks releases moved `snaq!` to SNaQ.jl. |
| ILS and introgression | R packages MSCquartets, ape, phangorn, devtools, quiblR, ggplot2, hash, ggtree, ggpubr and dplyr. The tree-pruning helper uses Python 3 and ETE3. QuIBL requires its own upstream Python environment. |
| Population genetics | GATK, Java, BWA module, Samtools, BCFtools, VCFtools, HTSlib `bgzip` and `tabix`, BEDTools, miniprot, CD-HIT-EST, PLINK, GCTA, ADMIXTURE, VCF2Dis and fastStructure under Python 2. R analysis uses the packages listed below. |

The population scripts reference Samtools 1.15.1, BCFtools 1.21 and
VCFtools 0.1.16 in their versioned module lines. Python 3 scripts import
SciPy for `scipy.stats.binomtest` and ETE3 for tree pruning. The
[requirements file](requirements.txt) lists these direct dependencies
without guessing the versions used by the study.

The STRUCTURE array calls the console executable. Set
`STRUCTURE_EXEC` for the installed version. The environment named
`fastStructure` in the supplied launcher was used to run the job.
See the [STRUCTURE run guide](../10-11_population_genetics/structure/README.md).

Population R scripts use vcfR, adegenet, StAMPP, ggplot2, gtable, dplyr,
scico, patchwork and the external ggDAPC helper. The plotting and DAPC
scripts can attempt to install missing R packages through their
configured CRAN sources. For offline execution, install these packages
in advance and set `STUDY_R_LIB` if a separate R library is needed.

Only explicit source versions are listed. Preserve the original
`sessionInfo()`, Conda exports and Julia manifest when available before
creating locked environments. Keep the Python 2 legacy tools isolated
from the Python 3 scripts.
