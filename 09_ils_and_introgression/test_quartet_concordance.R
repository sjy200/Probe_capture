#############################################
# MSCquartets analysis
# Test quartet concordance under the multispecies coalescent.
# R packages: MSCquartets, ape and phangorn.
#############################################

# 0. Load packages.
# install.packages("MSCquartets")
# install.packages("ape")
# install.packages("phangorn")

library(MSCquartets)
library(ape)
library(phangorn)

# 1. Input files.
# Usage: Rscript test_quartet_concordance.R [species_tree_file] [gene_tree_file]
args <- commandArgs(trailingOnly = TRUE)
species_tree_file <- if (length(args) >= 1) args[1] else "ASTRAL-pro3.treefile"
gene_tree_file <- if (length(args) >= 2) args[2] else "all.treefile"
for (input_file in c(species_tree_file, gene_tree_file)) {
  if (!file.exists(input_file)) stop("Tree file not found: ", input_file)
}

# Read the Newick species tree and its tip labels for T1.
species_tree <- paste(readLines(species_tree_file, warn = FALSE), collapse = "")
species_tips <- ape::read.tree(text = species_tree)$tip.label

# 2. Read gene trees.
gtrees <- read.tree(file = gene_tree_file)  # Read the multilocus Newick file.
cat("Read", length(gtrees), "gene trees\n")

tnames <- taxonNames(gtrees)  # Get the taxon IDs across gene trees.
cat("Taxa:", tnames, "\n")
if (!setequal(species_tips, tnames)) {
  stop("Species-tree and gene-tree tip labels differ. Gene trees only: ",
       paste(setdiff(tnames, species_tips), collapse = ", "),
       ". Species tree only: ", paste(setdiff(species_tips, tnames), collapse = ", "))
}

# 3. Tabulate quartet counts.
cat("Tabulating quartet counts...\n")
QT  <- quartetTable(gtrees)  # Tabulate quartet topologies.
RQT <- quartetTableResolved(QT)  # Keep the resolved counts.

# 4. Test the coalescent models.
cat("Running the T3 test with unspecified species-tree topology...\n")
pTable_T3 <- quartetTreeTestInd(RQT, "T3")
Qtest_T3  <- quartetStarTestInd(pTable_T3)

# cat("Running the T1 test for the specified species tree...\n")
pTable_T1 <- quartetTreeTestInd(RQT, "T1", speciestree=species_tree)
Qtest_T1  <- quartetStarTestInd(pTable_T1)

# 5. Draw the simplex plots.
cat("Drawing simplex plots...\n")
pdf("Simplex_T3.pdf")
quartetTestPlot(Qtest_T3, "T3", alpha=1e-06, beta=0.95)
dev.off()

pdf("Simplex_T1.pdf")
quartetTestPlot(Qtest_T1, "T1", alpha=1e-06, beta=0.95)
dev.off()

reject_prop_T3 <- mean(Qtest_T3[, "p_T3"] < 1e-06)
print(paste("T3 rejection percentage:", reject_prop_T3 * 100, "%"))
reject_prop_T1 <- mean(Qtest_T1[, "p_T1"] < 1e-06)
print(paste("T1 rejection percentage:", reject_prop_T1 * 100, "%"))

# 
# 6. Optional species-tree inference.
# cat("Inferring a species tree with QDC...\n")
# stree_QDC <- QDC(gtrees)
# write.tree(stree_QDC, file="SpeciesTree_QDC.nwk")
# pdf("SpeciesTree_QDC.pdf")
# plot(stree_QDC, main="Species Tree (QDC)")
# dev.off()
# 
# cat("Inferring a species tree with WQDC...\n")
# stree_WQDC <- WQDC(gtrees)
# write.tree(stree_WQDC, file="SpeciesTree_WQDC.nwk")
# pdf("SpeciesTree_WQDC.pdf")
# plot(stree_WQDC, main="Species Tree (WQDC)")
# dev.off()
# 
# 7. Optional NANUQ network inference.
# cat("Inferring a network with NANUQ...\n")
# NANUQ(Qtest_T3, outfile="NANUQdist", alpha=0.01, beta=0.95)
# dist <- NANUQdist(Qtest_T3, outfile="NANUQdist")
# nn <- neighborNet(dist)
# 
# pdf("SpeciesNetwork_NANUQ.pdf")
# plot(nn, "2D", main="Species Network (NANUQ)")
# dev.off()

cat("Analysis complete. Output files:\n",
    "- Simplex_T1.pdf / Simplex_T3.pdf: quartet test plots\n",
    "- SpeciesTree_QDC.nwk / .pdf: QDC species tree (optional)\n",
    "- SpeciesTree_WQDC.nwk / .pdf: WQDC species tree (optional)\n",
    "- SpeciesNetwork_NANUQ.pdf: NANUQ network (optional)\n")

