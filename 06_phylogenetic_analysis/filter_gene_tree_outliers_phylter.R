#!/usr/bin/env Rscript

# Usage: Rscript filter_gene_tree_outliers_phylter.R working_directory species_code.csv

## Default repo
#local({r <- getOption("repos")
#       r["CRAN"] <- "http://cran.r-project.org" 
#       options(repos=r)
#})

# load packages
#requiredpkgs <- c("devtools", "ape", "phytools", "seqinr")
#for(p in requiredpkgs){
#  if(!require(p,character.only = TRUE)) install.packages(p)
#  library(p,character.only = TRUE)
#}

#if (!require("phylter",character.only = TRUE)) install_github("damiendevienne/phylter")
library(phylter)
library(ape)
library(treeio)
library(seqinr)
library(phangorn)

# take arguments
args <- commandArgs(trailingOnly = TRUE)
workingdir = as.character(args[1])
spcode_file = as.character(args[2])

# Set paths
spcode <- read.csv(spcode_file, header = T, na.strings = "")
setwd(workingdir)

# Define clades
Heterotremata <- as.character(spcode$Abbreviation[spcode$subphylum=="Heterotremata"])
Pinnotheridae <- as.character(spcode$Abbreviation[spcode$subphylum=="Pinnotheridae"])
Ocypodidae <- as.character(spcode$Abbreviation[spcode$order=="Ocypodidae"])
Varunidae <- as.character(spcode$Abbreviation[spcode$order=="Varunidae"])
Grapsidae <- as.character(spcode$Abbreviation[spcode$order=="Grapsidae"])
Sesarmidae <- as.character(spcode$Abbreviation[spcode$order=="Sesarmidae"])

# Read tree files
files <- list.files(pattern="*.tree")
doubtfultree <- list()
oritrees <- list()
for (i in 1:length(files)){
  tmp <- midpoint(read.newick(files[i]))
  tmp$tip.label <- gsub("@.*", "", tmp$tip.label)
  
  outgroup <- Heterotremata[Heterotremata %in% tmp$tip.label]
  if (length(outgroup)==1){
    tmp <- root(tmp, outgroup = outgroup, resolve.root = T)
  } else if (length(outgroup)>1) {
    if (is.monophyletic(tmp, outgroup)){
      tmp <- root(tmp, node = getMRCA(tmp, outgroup), resolve.root = T)
    } else { 
      doubtfultree <- c(doubtfultree, paste(files[i], "Heterotremata", sep = "|"))}
  } else {
    outgroup <- Pinnotheridae[Pinnotheridae %in% tmp$tip.label]
    if (length(outgroup)==1){
      tmp <- root(tmp, outgroup = outgroup, resolve.root = T)
    } else if (length(outgroup)>1) {
      if (is.monophyletic(tmp, outgroup)){
        tmp <- root(tmp, node = getMRCA(tmp, outgroup), resolve.root = T)
      } else { 
        doubtfultree <- c(doubtfultree, paste(files[i], "Pinnotheridae", sep = "|"))}
    }
  }
  oritrees[[i]] <- tmp
}

write.table(file = "doubtful_rooting", doubtfultree, row.names = F, quote = F)

class(oritrees) <- "multiPhylo"
#class(trees) <- "multiPhylo"

treenames <- gsub(pattern = ".tree", replacement = "", x = files)

# ori_results <- phylter(oritrees, gene.names=treenames, distance="nodal", Norm = "median")
#full_results <- phylter(trees, gene.names=treenames, distance="nodal", keep.species = FALSE, Norm = TRUE)

ori_results <- phylter(
  X = oritrees,  # Input gene trees as a multiPhylo object.
  gene.names = treenames,  # Locus names.
  distance = "nodal",  # Use nodal distances to compare tree topologies.
  bvalue = 10,  # Support cutoff supplied to phylter.
  k = 1.1,  # Outlier threshold multiplier for species within genes.
  k2 = 1.1,  # Outlier threshold multiplier for whole genes.
  Norm = "median",  # Median normalization reduces rate effects.
  Norm.cutoff = 0.001,  # Discard trees below the normalization cutoff.
  test.island = TRUE,  # Check for isolated outlier groups.
  verbose = TRUE,  # Show progress output.
  stop.criteria = 1e-4,  # Convergence criterion.
  parallel = TRUE  # Use parallel processing.
)

outdir <- "phylter_results1.1"
if (!dir.exists(outdir)) dir.create(outdir)

# Write the phylter summary.
sink(file.path(outdir, "summary_phylter.txt"))
cat("===== SUMMARY OF PHYLTER RESULTS =====\n\n")
print(summary(ori_results))
sink()

message("[OK] Summary saved to phylter_results/summary_phylter.txt")

# Plot gene and species outliers.
pdf(file.path(outdir, "gene_outliers.pdf"),title = "Outliers in genes", height = 8.27, width = nrow(spcode)*0.1)
plot(ori_results, "genes", cex = 0.2)
dev.off()

pdf(file.path(outdir, "species_outliers.pdf"),title = "Outliers in species", height = 8.27, width = nrow(spcode)*0.1)
plot(ori_results, "species", cex = 0.2)
dev.off()

message("[OK] Outlier plots generated")

# Export the outlier table.
outliers <- as.data.frame(ori_results$Final$Outliers)
write.table(outliers,
            file = file.path(outdir, "outliers.tsv"),
            row.names = FALSE, sep = "\t", quote = FALSE)
message("[OK] Outlier list written to outliers.tsv")

# Trim trees and sequence alignments.
trimmedtrees <- list()
trimmedinfo <- data.frame(Gene = character(),
                          N_outliers = integer(),
                          Outlier_names = character(),
                          stringsAsFactors = FALSE)

count <- 1
complete_outliers <- ori_results$Final$CompleteOutliers$ComplOutGN

for (i in seq_along(oritrees)) {
  gname <- treenames[i]
  # Skip loci flagged as complete outliers.
  if (gname %in% complete_outliers) next

  # Get the flagged taxa for the current locus.
  out_tips <- outliers$V2[outliers$V1 == gname]

  tmp_tree <- oritrees[[i]]

  # Prune the flagged tips.
  if (length(out_tips) > 0) {
    tmp_tree <- drop.tip(tmp_tree, as.character(out_tips))
  }

  # Save the pruned tree.
  treefile <- file.path(outdir, paste0(gname, ".trimmed.nwk"))
  write.tree(tmp_tree, file = treefile)

  # Subset the matching sequence alignment.
  seqfile <- paste0(gname, ".fas")
  if (file.exists(seqfile)) {
    tmpseq <- read.fasta(seqfile, as.string = TRUE, seqtype = "AA")
    keepseq <- tmpseq[!gsub("@.*", "", names(tmpseq)) %in% out_tips]
    write.fasta(keepseq, names(keepseq),
                file.out = file.path(outdir, paste0(gname, ".trimmed.fas")))
  } else {
    warning(paste("[WARN] Sequence file not found:", seqfile))
  }

  trimmedtrees[[count]] <- tmp_tree
  trimmedinfo[count, ] <- c(gname, length(out_tips),
                            ifelse(length(out_tips) > 0, paste(out_tips, collapse = ","), "None"))
  count <- count + 1
}

class(trimmedtrees) <- "multiPhylo"
write.table(trimmedinfo,
            file = file.path(outdir, "trimmed_info.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
message("[OK] Trimmed trees & sequences generated")

# sink("summary_phylter")
# print(summary(ori_results)) # Get a summary: nb of outliers, gain in concordance, etc.
# sink()

# pdf("gene_outliers.pdf", title = "Outliers in genes", height = 8.27, width = length(treenames)*0.2)
# plot(ori_results, "genes", cex = 0.2) # show the number of species in each gene, and how many per gene are outliers 
# dev.off()

# pdf("species_outliers.pdf", title = "Outliers in species", height = 8.27, width = nrow(spcode)*0.1)
# plot(ori_results, "species", cex = 0.2) # show the number of genes where each species is found, and how many are outliers
# dev.off()

# # plot2WR(results) # compare before and after genes x species matrices, highlighting missing data and outliers identified. 
# # plotDispersion(results) # plot the dispersion of data before and after outlier removal. One dot represents one gene x species association.
# # plotRV(results) # plot the genes x genes matrix showing pairwise correlation between genes. 
# # plotopti(results) #plot optimization scores during optimization.

# # Remove outliers from tree and sequence file
# outliers <- as.data.frame(ori_results$Final$Outliers)
# write.table(file = "outliers", outliers, row.names = F, quote = F)

# trimmedtrees <- list()
# trimmedtreenames <- NULL
# trimmedtreeinfo <- data.frame(treenames=NA, N_outlier=NA, Outliers=NA)
# count <- 1

# for (i in 1:length(oritrees)){
  # if ( ! treenames[i] %in% ori_results$Final$CompleteOutliers$ComplOutGN ) {
    # outliertips <- outliers$V2[outliers$V1==treenames[i]]
    # tmp <- drop.tip(oritrees[[i]], as.character(outliertips)) # remove outlier tips
    # trimmedtrees[[count]] <- tmp
    # trimmedtreenames[[count]] <- treenames[i]
    # trimmedtreeinfo[count,] <- c(treenames[i], length(outliertips), paste(outliertips, collapse = ","))
    # count <- count+1
    
    # write trimmed tree
    # write.tree(tmp, file = paste0(treenames[i],".trimmed.nwk"))
    # tmpseq <- read.fasta(paste0(treenames[i], ".fas"), as.string = T, seqtype = "AA")
    # keepseq <- tmpseq[! gsub("@.*", "", names(tmpseq)) %in% outliertips]
    # write.fasta(keepseq, names(keepseq), file.out = paste0(treenames[i], ".trimmed.fas"))
  # }
# }
# class(trimmedtrees) <- "multiPhylo"

# test monophyly

checkmono <- function(clade, trees){
  poly <- NULL
  missing <- NULL
  
  for (i in trees){
    missing <- clade[!clade %in% i$tip.label]
    if (length(missing)==0){
      poly <- c(poly, ifelse(is.monophyletic(i, clade), 0, 1)) # 0 is mono, 1 is poly, NA is missing or only one taxon
    } else if ( length(missing) < length(clade) & (length(clade)-length(missing)) != 1){
      tmp <- drop.tip(i, as.character(missing))
      poly <- c(poly, ifelse(is.monophyletic(i, clade), 0, 1)) # 0 is mono, 1 is poly, NA is missing or only one taxon
    } else {
      poly <- c(poly, NA)
    }
  }
  return(poly)
}

# poly_Heterotremata <- checkmono(Heterotremata, trimmedtrees)
# poly_Pinnotheridae <- checkmono(Pinnotheridae, trimmedtrees)
# poly_Ocypodidae <- checkmono(Ocypodidae, trimmedtrees)
# poly_Varunidae <- checkmono(Varunidae, trimmedtrees)
# poly_Grapsidae <- checkmono(Grapsidae, trimmedtrees)
# poly_Sesarmidae <- checkmono(Sesarmidae, trimmedtrees)

# polyinfo <- cbind(trimmedtreenames, poly_Heterotremata, poly_Pinnotheridae, poly_Ocypodidae, poly_Varunidae, poly_Grapsidae, poly_Sesarmidae)
# write.table(polyinfo, quote = F, row.names = F, sep = "\t", file = "polyphyletic_clade.tab")

polyinfo <- data.frame(Gene = trimmedinfo$Gene)
clades <- list(Heterotremata, Pinnotheridae, Ocypodidae, Varunidae, Grapsidae, Sesarmidae)
clade_names <- c("Heterotremata", "Pinnotheridae", "Ocypodidae", "Varunidae", "Grapsidae", "Sesarmidae")

for (k in seq_along(clades)) {
  cname <- clade_names[k]
  polyinfo[[cname]] <- checkmono(clades[[k]], trimmedtrees)
}

write.table(polyinfo,
            file = file.path(outdir, "polyphyletic_clade.tab"),
            sep = "\t", quote = FALSE, row.names = FALSE)

message("[OK] Monophyly test completed -> polyphyletic_clade.tab")
message("[OK] All analysis finished successfully")

# Collect and write warning messages.
all_warnings <- warnings()
if (length(all_warnings) > 0) {
  warn_file <- file.path(outdir, "warnings.log")
  sink(warn_file)
  cat("===== WARNINGS DURING EXECUTION =====\n\n")
  print(all_warnings)
  sink()
  message("[WARN] Warnings detected. See details in ", warn_file)
} else {
  message("[OK] No warnings detected.")
}
