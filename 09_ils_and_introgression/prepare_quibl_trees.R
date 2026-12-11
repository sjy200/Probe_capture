#!/usr/bin/env Rscript
# Prepare the renamed, pruned and rooted trees for the clade-level QuIBL analysis.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2L) {
    stop("Usage: Rscript prepare_quibl_trees.R [all.treefile] [rooted_cleaned.treefile]")
}
input_file <- if (length(args) >= 1L) args[1] else "all.treefile"
output_file <- if (length(args) >= 2L) args[2] else "rooted_cleaned.treefile"

tree_lines <- readLines(input_file, warn = FALSE)
tree_lines <- gsub("_", "-", tree_lines, fixed = TRUE)
tree_lines <- gsub(".ORP", "", tree_lines, fixed = TRUE)
tree_lines <- gsub(".contigs", "", tree_lines, fixed = TRUE)
trees <- ape::read.tree(text = tree_lines)
if (inherits(trees, "phylo")) {
    trees <- list(trees)
}
if (!length(trees)) {
    stop("No gene trees were read from ", input_file)
}

prune_taxon <- "Liagore-rubromaculata"
root_taxon <- "Ovalipes-punctatus"
cleaned <- list()

for (tree in trees) {
    if (prune_taxon %in% tree$tip.label) {
        tree <- ape::drop.tip(tree, prune_taxon)
    }
    if (root_taxon %in% tree$tip.label) {
        rooted <- tryCatch(
            ape::root(tree, outgroup = root_taxon, resolve.root = TRUE),
            error = function(error) NULL
        )
        if (!is.null(rooted)) {
            rooted$node.label <- NULL
            cleaned[[length(cleaned) + 1L]] <- rooted
        }
    }
}

if (!length(cleaned)) {
    stop("No trees could be rooted using ", root_taxon)
}
class(cleaned) <- "multiPhylo"
ape::write.tree(cleaned, file = output_file)
cat("Saved", length(cleaned), "of", length(trees), "trees to", output_file, "\n")
