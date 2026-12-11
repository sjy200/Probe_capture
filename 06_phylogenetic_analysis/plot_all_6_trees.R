library(ggtree)
library(treeio)
library(ape)
library(stringr)
library(phytools)
library(ggplot2)
library(dplyr)
library(readxl)

# Plot settings
# Font sizes and taxonomic strip width.
SPECIES_FONT_SIZE <- 3.5 # Species label font size.
STRIP_FONT_SIZE   <- 3.2 # Family and superfamily label font size.
STRIP_BAR_SIZE    <- 3.0 # Taxonomic strip bar width.

# Dimensions of the 2 by 3 node support tiles.
BOX_WIDTH_X       <- 0.007 # Tile width as a proportion of the horizontal tree scale.
BOX_HEIGHT_Y      <- 0.17 # Tile height in y-axis units.

# Offsets for the taxonomic strips.
OFFSET_FAMILY      <- 0.25 # Family strip offset.
OFFSET_SUPERFAMILY <- 0.42 # Superfamily strip offset.
TEXT_GAP_COEFF     <- 0.008 # Spacing between labels and strips.

# Export settings.
SAVE_WIDTH  <- 16 # Figure width in inches.
SAVE_HEIGHT <- 13 # Figure height in inches.
TREE_X_MAX_MULTIPLIER <- 1.55 # Horizontal space reserved for the tip labels and strips.


# Six tree inputs and figure outputs.
# DNA inputs for the top row.
PATH_NUC_BAYESIAN <- "DNAExaBayes_ConsensusExtendedMajorityRuleNewick.myCons" # DNA Bayesian consensus and base tree.
PATH_NUC_ML       <- "DNAiqtree_concat.treefile" # DNA maximum-likelihood tree.
PATH_NUC_ASTRAL   <- "DNA_astral-pro3_2.treefile" # DNA ASTRAL tree.

# Amino-acid inputs for the bottom row.
PATH_AA_BAYESIAN  <- "AA.myCons" # Amino-acid Bayesian consensus.
PATH_AA_ML        <- "AAiqtree_concat.treefile" # Amino-acid maximum-likelihood tree.
PATH_AA_ASTRAL    <- "AA_astral-pro3_2.treefile" # Amino-acid ASTRAL tree.

TAXONOMY_PATH     <- Sys.getenv("FIG6_TAXONOMY", "species_list.xlsx") # Taxonomy table for matching the plotted tip labels.
PDF_PATH          <- "6trees_combined_phylo_tree.pdf"
JPG_PATH          <- "6trees_combined_phylo_tree.jpg"


# Tree loading and rooting.
NODE_REROOT <- 48 # Historical node setting. The active calls use interactive rooting.

# ----------------------------------------------------
# Standard loader for Bayesian and ML trees with branch lengths.
# ----------------------------------------------------
root_tree_standard <- function(path) {
  tr <- read.newick(path)

  # Replace empty and Root labels.
  labels_to_replace <- c("", " ", "Root")
  tr$node.label[tr$node.label %in% labels_to_replace] <- NA

  # Reroot interactively while preserving the supplied branch lengths.
  tr <- phytools::reroot(tr, interactive = TRUE, edgelabel = TRUE, resolve.root = TRUE)
  return(tr)
}

# ----------------------------------------------------
# Alternative ASTRAL loader with terminal branch lengths filled in.
# ----------------------------------------------------
root_tree_astral <- function(path) {
  tr <- read.newick(path)
  n_tips <- length(tr$tip.label)

  # Set terminal branch lengths to one for this ASTRAL loader.
  if (is.null(tr$edge.length)) {
    tr$edge.length <- rep(1, nrow(tr$edge))
  } else {
    tr$edge.length[is.na(tr$edge.length) | is.nan(tr$edge.length) | is.infinite(tr$edge.length)] <- 1
    tip_edge_indices <- which(tr$edge[, 2] <= n_tips)
    tr$edge.length[tip_edge_indices] <- 1
  }

  # Replace empty and Root labels.
  labels_to_replace <- c("", " ", "Root")
  tr$node.label[tr$node.label %in% labels_to_replace] <- NA

  # Choose the root interactively.
  tr <- phytools::reroot(tr, interactive = TRUE, edgelabel = TRUE, resolve.root = TRUE)
  return(tr)
}

# ----------------------------------------------------
# Read and reroot the six inputs.
# ----------------------------------------------------
# Use the standard loader on the six prepared input trees.
tree_nuc_bay    <- root_tree_standard(PATH_NUC_BAYESIAN)
tree_nuc_ml     <- root_tree_standard(PATH_NUC_ML)
tree_aa_bay     <- root_tree_standard(PATH_AA_BAYESIAN)
tree_aa_ml      <- root_tree_standard(PATH_AA_ML)
tree_nuc_astral <- root_tree_standard(PATH_NUC_ASTRAL)
tree_aa_astral  <- root_tree_standard(PATH_AA_ASTRAL)
# Optional ASTRAL loader for inputs with missing branch lengths.
# tree_nuc_astral <- root_tree_astral(PATH_NUC_ASTRAL)
# tree_aa_astral  <- root_tree_astral(PATH_AA_ASTRAL)

N_TIPS <- length(tree_nuc_bay$tip.label)

# Read and match the taxonomic metadata.
clean_name <- function(x) {
  gsub("[_ -]", "", trimws(tolower(x)))
}

info <- if (grepl("\\.tsv$", TAXONOMY_PATH, ignore.case = TRUE)) {
  read.delim(TAXONOMY_PATH, stringsAsFactors = FALSE)
} else {
  as.data.frame(read_excel(TAXONOMY_PATH))
}
colnames(info) <- trimws(colnames(info))
info <- as.data.frame(lapply(info, function(x) {
  if (is.character(x)) gsub("\\r", "", trimws(x)) else x
}), stringsAsFactors = FALSE)

tree_tips <- tree_nuc_bay$tip.label
tree_tips_clean <- clean_name(tree_tips)
names(tree_tips) <- tree_tips_clean

info$species_clean <- clean_name(info$species)
info$species <- tree_tips[info$species_clean]
info <- info[!is.na(info$species), ]
info <- info[, c("species", setdiff(names(info), "species"))]

# Family color palette.
prof_colors <- c(
  "#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00",
  "#56B4E9", "#661100", "#999933", "#332288", "#117733",
  "#44AA99", "#88CCEE", "#DDCC77", "#CC6677", "#AA4499"
)

get_taxon_color <- function(taxon_name, reference_info) {
  if (taxon_name %in% c("Outgroup")) return("#808080")
  all_taxa <- unique(c(reference_info$family, reference_info$superfamily))
  all_taxa <- all_taxa[!all_taxa %in% c("Outgroup", NA, "NA")]
  idx <- match(taxon_name, all_taxa)
  if (is.na(idx)) return("#808080")
  return(prof_colors[((idx - 1) %% length(prof_colors)) + 1])
}

unique_families <- unique(info$family)
family_colors <- sapply(unique_families, function(f) get_taxon_color(f, info))
names(family_colors) <- unique_families


# Clade matching and support colors.
get_descendant_tips <- function(tree, node) {
  n_tips <- length(tree$tip.label)
  if (node <= n_tips) return(tree$tip.label[node])
  sub_tree <- extract.clade(tree, node)
  return(sub_tree$tip.label)
}

# Parse support labels from Bayesian, ML and ASTRAL outputs, including pp1 and slash-separated values.
parse_support_val <- function(val_str) {
  if (is.null(val_str) || is.na(val_str) || val_str == "" || val_str == "Root") return(NA)
  val_str <- gsub("[()'\" ]", "", val_str)
  if (grepl("pp[1-3]=", val_str)) {
    val_str <- str_extract(val_str, "(?<=pp1=)[0-9.]+")
  }
  if (grepl("/", val_str)) {
    parts <- unlist(strsplit(val_str, "/"))
    val_str <- parts[length(parts)]
  }
  val <- suppressWarnings(as.numeric(val_str))
  return(val)
}

# Map support and topological agreement to black, gray or white.
get_clade_color <- function(ref_tips, target_tree) {
  clean_ref <- gsub("[_ -]", "", trimws(tolower(ref_tips)))
  clean_target_tips <- gsub("[_ -]", "", trimws(tolower(target_tree$tip.label)))

  matched_target_tips <- target_tree$tip.label[match(clean_ref, clean_target_tips)]
  matched_target_tips <- matched_target_tips[!is.na(matched_target_tips)]

  if (length(matched_target_tips) == 0) return("white")
  if (length(matched_target_tips) == length(target_tree$tip.label)) return("black") # Root of the entire tree.

  # Check whether the corresponding tips form a monophyletic group.
  if (!ape::is.monophyletic(target_tree, matched_target_tips)) {
    return("white") # Color conflicting clades white.
  }

  # Look up the most recent common ancestor.
  if (length(matched_target_tips) > 1) {
    target_node <- ape::getMRCA(target_tree, matched_target_tips)
  } else {
    target_tip_idx <- match(matched_target_tips, target_tree$tip.label)
    target_node <- target_tree$edge[target_tree$edge[, 2] == target_tip_idx, 1]
  }

  if (is.null(target_node) || is.na(target_node)) return("white")

  n_tips_target <- length(target_tree$tip.label)
  node_idx <- target_node - n_tips_target

  if (node_idx == 1) return("black")

  raw_label <- target_tree$node.label[node_idx]
  val <- parse_support_val(raw_label)

  # Treat the first two monophyletic basal nodes as supported when their labels are missing.
  if (is.na(val)) {
    if (node_idx <= 2) return("black") else return("white")
  }

  # Convert proportional support to a percentage.
  if (val <= 1.0) val <- val * 100

  if (val >= 95) {
    return("black") # High support.
  } else if (val >= 90) {
    return("#808080") # Intermediate support.
  } else {
    return("white") # Low support.
  }
}

# Evaluate support from all six trees at each internal node.
n_nodes <- tree_nuc_bay$Nnode
all_internal_nodes <- (N_TIPS + 1):(N_TIPS + n_nodes)

box_status <- data.frame(node = all_internal_nodes) %>%
  rowwise() %>%
  mutate(
    tips = list(get_descendant_tips(tree_nuc_bay, node)),
    # Top row in order of Bayesian, ML and ASTRAL analysis on DNA.
    DNA_Bay    = get_clade_color(tips, tree_nuc_bay),
    DNA_ML     = get_clade_color(tips, tree_nuc_ml),
    DNA_ASTRAL = get_clade_color(tips, tree_nuc_astral),
    # Bottom row in order of Bayesian, ML and ASTRAL analysis on amino acids.
    AA_Bay     = get_clade_color(tips, tree_aa_bay),
    AA_ML      = get_clade_color(tips, tree_aa_ml),
    AA_ASTRAL  = get_clade_color(tips, tree_aa_astral)
  ) %>%
  ungroup()


# Plot the base tree.
phy_tree <- as.phylo(tree_nuc_bay)
max_x <- max(node.depth.edgelength(phy_tree))

p_tree <- ggtree(tree_nuc_bay, ladderize = FALSE, aes(color = family)) %<+% info +
  scale_color_manual(values = family_colors) +
  geom_tiplab(aes(label = str_replace_all(label, "[_-]", " ")),
              size = SPECIES_FONT_SIZE, offset = 0.002, align = TRUE) +
  xlim(0, max_x * TREE_X_MAX_MULTIPLIER)


# Build the 2 by 3 node support tile coordinates.
node_positions <- p_tree$data %>%
  filter(node %in% box_status$node) %>%
  select(node, x, y)

box_data <- box_status %>%
  inner_join(node_positions, by = "node")

# Width and height of one tile.
W <- max_x * BOX_WIDTH_X
H <- BOX_HEIGHT_Y

rect_list <- list()

for (i in 1:nrow(box_data)) {
  row <- box_data[i, ]
  cx <- row$x
  cy <- row$y

  # Top row for the DNA trees.
  # Top left, DNA Bayesian.
  rect_list[[length(rect_list) + 1]] <- data.frame(
    xmin = cx - 1.5 * W, xmax = cx - 0.5 * W, ymin = cy, ymax = cy + H, fill = row$DNA_Bay
  )
  # Top middle, DNA ML.
  rect_list[[length(rect_list) + 1]] <- data.frame(
    xmin = cx - 0.5 * W, xmax = cx + 0.5 * W, ymin = cy, ymax = cy + H, fill = row$DNA_ML
  )
  # Top right, DNA ASTRAL.
  rect_list[[length(rect_list) + 1]] <- data.frame(
    xmin = cx + 0.5 * W, xmax = cx + 1.5 * W, ymin = cy, ymax = cy + H, fill = row$DNA_ASTRAL
  )

  # Bottom row for the amino-acid trees.
  # Bottom left, amino-acid Bayesian.
  rect_list[[length(rect_list) + 1]] <- data.frame(
    xmin = cx - 1.5 * W, xmax = cx - 0.5 * W, ymin = cy - H, ymax = cy, fill = row$AA_Bay
  )
  # Bottom middle, amino-acid ML.
  rect_list[[length(rect_list) + 1]] <- data.frame(
    xmin = cx - 0.5 * W, xmax = cx + 0.5 * W, ymin = cy - H, ymax = cy, fill = row$AA_ML
  )
  # Bottom right, amino-acid ASTRAL.
  rect_list[[length(rect_list) + 1]] <- data.frame(
    xmin = cx + 0.5 * W, xmax = cx + 1.5 * W, ymin = cy - H, ymax = cy, fill = row$AA_ASTRAL
  )
}

df_rects <- do.call(rbind, rect_list)

# Overlay the support tiles on the internal nodes.
p_tree <- p_tree +
  geom_rect(
    data = df_rects,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill),
    color = "red",
    linewidth = 0.2,
    inherit.aes = FALSE
  ) +
  scale_fill_identity()


# Draw family and superfamily strips.
plot_data <- p_tree$data
tip_df <- plot_data[plot_data$isTip, ]
tip_df <- tip_df[order(tip_df$y), ]

get_runs <- function(df, col_name) {
  vals <- as.character(df[[col_name]])
  labels <- df$label
  y_vals <- df$y
  n <- length(vals)
  if (n == 0) return(data.frame())
  runs <- rle(vals)
  runs_df <- data.frame(taxon = runs$values, length = runs$lengths, stringsAsFactors = FALSE)
  end_idx <- cumsum(runs$lengths)
  start_idx <- end_idx - runs$lengths + 1
  runs_df$start_tip <- labels[start_idx]
  runs_df$end_tip <- labels[end_idx]
  runs_df$start_y <- y_vals[start_idx]
  runs_df$end_y <- y_vals[end_idx]
  runs_df <- runs_df[!is.na(runs_df$taxon) & runs_df$taxon != "" & runs_df$taxon != "NA", ]
  if (nrow(runs_df) == 0) return(runs_df)

  taxon_counts <- table(runs_df$taxon)
  runs_df <- runs_df[order(-runs_df$start_y), ]
  occurrences <- list()
  runs_df$label_to_draw <- sapply(1:nrow(runs_df), function(i) {
    tax <- runs_df$taxon[i]
    display_name <- ifelse(tax %in% c("Outgroup"), "Outgroup", tax)
    if (taxon_counts[[tax]] > 1) {
      if (is.null(occurrences[[tax]])) occurrences[[tax]] <<- 1 else occurrences[[tax]] <<- occurrences[[tax]] + 1
      return(paste(display_name, occurrences[[tax]]))
    }
    return(display_name)
  })
  return(runs_df)
}

max_x_val <- max(plot_data$x, na.rm = TRUE)
offset_fam <- max_x_val * OFFSET_FAMILY
offset_sup <- max_x_val * OFFSET_SUPERFAMILY
text_gap   <- max_x_val * TEXT_GAP_COEFF

add_taxonomic_strip <- function(plot_obj, run_df, offset_val, text_gap_val) {
  for (i in seq_len(nrow(run_df))) {
    run <- run_df[i, ]
    bar_color <- get_taxon_color(run$taxon, info)
    is_single <- (run$start_tip == run$end_tip)
    extend_val <- if (is_single) 0.38 else 0

    plot_obj <- plot_obj + geom_strip(
      taxa1 = run$start_tip, taxa2 = run$end_tip, label = run$label_to_draw,
      offset = offset_val, offset.text = text_gap_val, align = TRUE,
      color = bar_color, fontsize = STRIP_FONT_SIZE, barsize = STRIP_BAR_SIZE,
      extend = extend_val, fontface = "plain"
    )
  }
  return(plot_obj)
}

p_tree <- add_taxonomic_strip(p_tree, get_runs(tip_df, "family"), offset_fam, text_gap)
p_tree <- add_taxonomic_strip(p_tree, get_runs(tip_df, "superfamily"), offset_sup, text_gap)

p_tree <- p_tree + theme_tree() +
  scale_y_continuous(limits = c(0.4, N_TIPS + 0.6), expand = c(0, 0)) +
  theme(
    legend.position = "none",
    plot.margin = margin(10, 15, 10, 10, "pt")
  )


# Export the final figure.
ggsave(filename = PDF_PATH, plot = p_tree, width = SAVE_WIDTH, height = SAVE_HEIGHT, device = "pdf", limitsize = FALSE)
ggsave(filename = JPG_PATH, plot = p_tree, width = SAVE_WIDTH, height = SAVE_HEIGHT, units = "in", dpi = 300, device = "jpeg")

cat("Saved the six-tree support figure to", PDF_PATH, "and", JPG_PATH, "\n")
