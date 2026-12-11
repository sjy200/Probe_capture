#!/usr/bin/env Rscript
my_lib <- Sys.getenv("STUDY_R_LIB", "")

# Prepend the configured R package library.
.libPaths(c(my_lib, .libPaths()))

# ==============================================================================
# 0. Environment and package loading
# ==============================================================================
# Set a CRAN mirror for package installation.
options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))

# Include scico and patchwork for visualization.
packages <- c("vcfR", "adegenet", "ggplot2", "dplyr", "tidyr", 
              "ggpubr", "RColorBrewer", "devtools", "patchwork", "scico")

for (p in packages) {
  if (!requireNamespace(p, quietly = TRUE)) {
    cat(">>> Installing missing package:", p, "\n")
    install.packages(p, lib = my_lib) 
  }
}
lapply(packages, library, character.only = TRUE)

# Load the ggDAPC helper functions.
ggdapc_local_path <- Sys.getenv("GGDAPC_SCRIPT", "ggDAPC.R")

if (file.exists(ggdapc_local_path)) {
  source(ggdapc_local_path)
} else {
  stop("Error: File not found at ", ggdapc_local_path)
}

# Analysis inputs and output prefix
vcf_file <- Sys.getenv("DAPC_VCF", "target_introns.recode.vcf")
pop_file <- Sys.getenv("POP_MAP", "pop.map")
out_prefix <- "DAPC_Result"

# Normalize sample identifiers.
clean_ids <- function(x){
  x <- trimws(x)
  x <- gsub(":", "_", x)
  x <- gsub("\\s+", "_", x)
  return(x)
}

# ==============================================================================
# 1. Read, clean and impute the genotype data.
# ==============================================================================
cat(">>> Step 1: Loading and Cleaning Data...\n")

vcf <- read.vcfR(vcf_file, verbose = FALSE)
gl <- vcfR2genlight(vcf)
indNames(gl) <- clean_ids(indNames(gl))

popmap <- read.table(pop_file, header=FALSE, stringsAsFactors=FALSE)
colnames(popmap) <- c("IND", "POP")
popmap$IND <- clean_ids(popmap$IND)

common_inds <- intersect(indNames(gl), popmap$IND)
if(length(common_inds) == 0) stop("Error: No matching IDs between VCF and pop.map!")

ploidy(gl) <- 2 
keep_indices <- match(common_inds, indNames(gl))
gl <- gl[keep_indices, ]

matched_pop_info <- popmap$POP[match(indNames(gl), popmap$IND)]
pop(gl) <- as.factor(matched_pop_info)

cat(">>> Step 1.4: Imputing missing data (Mean Imputation)...\n")
mat <- tab(gl, NA.method = "mean")
cat(">>> Imputation finished.\n")

# ==============================================================================
# Part A. DAPC with prior population assignments.
# ==============================================================================
cat("\n========================================================\n")
cat(">>> PART A: Running DAPC with Prior Populations...\n")
cat("========================================================\n")

max_pc <- round(nInd(gl) / 3)  
set.seed(999)
xval <- xvalDapc(mat, pop(gl), 
                 n.pca.max = max_pc, 
				 n.pca = 1:max_pc,
                 training.set = 0.9,
                 result = "groupMean", 
                 center = TRUE, scale = FALSE,
                 n.rep = 30, xval.plot = FALSE)

if (length(xval$`Number of PCs Achieving Lowest MSE`) > 0) {
  optim_pc_prior <- as.numeric(xval$`Number of PCs Achieving Lowest MSE`[1])
} else {
  optim_pc_prior <- round(nInd(gl) / 3)
}

n_da_prior <- length(levels(pop(gl))) - 1
dapc_prior <- dapc(mat, pop(gl), n.pca = optim_pc_prior, n.da = n_da_prior)

# ==============================================================================
# Custom group colors
# ==============================================================================
all_groups <- levels(dapc_prior$grp) 
n_groups <- length(all_groups)

color_palette <- c("blue", "cyan", "darkgreen", "orange", "purple", "brown", "red", "pink", "darkblue", "gray50")

if (n_groups > length(color_palette)) {
  warning("The specified colors do not cover all populations.")
}

group_colors <- setNames(color_palette[1:n_groups], all_groups)


# ==============================================================================
# Draw plots using the group colors.
# ==============================================================================
cat(">>> Generating plots using ggDAPC with custom colors...\n")

# Scatterplot with manual color and fill scales.
p_scatter <- ggDapc(dapc_prior, cstar=FALSE, ellipse=FALSE, labels=TRUE) + 
  scale_color_manual(values = group_colors) + 
  scale_fill_manual(values = group_colors) + 
  theme_bw() + 
  labs(title = "DAPC Analysis (Populations)")

ggsave(paste0(out_prefix, "_ggDAPC_Scatter.pdf"), p_scatter, width=8, height=6)

# Compoplot with manual fill scales.
cat(">>> Plotting Compoplot...\n")
p_compo <- ggCompoplot(dapc_prior) + 
  scale_fill_manual(values = group_colors) + 
  scale_color_manual(values = group_colors) +  # Keep outlines from inheriting group colors.
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6)) +
  labs(title = "Membership Probabilities")

ggsave(paste0(out_prefix, "_ggDAPC_Compoplot.pdf"), p_compo, width=12, height=6)

# Composite figure using patchwork.
cat(">>> Generating Composite Plot with Patchwork...\n")

layout <- c(
  patchwork::area(t = 1, l = 1, b = 4, r = 3), 
  patchwork::area(t = 1, l = 4, b = 2, r = 4), 
  patchwork::area(t = 3, l = 4, b = 4, r = 4), 
  patchwork::area(t = 5, l = 1, b = 6, r = 4)  
)

# Apply population colors before combining plots.
p_scatter_for_composite <- ggDapc(dapc_prior, cstar=FALSE, ellipse=FALSE, labels=TRUE) + 
                           scale_color_manual(values = group_colors) + 
                           scale_fill_manual(values = group_colors)

p_compo_for_composite <- ggCompoplot(dapc_prior) + 
                         scale_fill_manual(values = group_colors) + 
                         scale_color_manual(values = group_colors)

p_combined <- p_scatter_for_composite + 
              ggPCvar(dapc_prior) + 
              ggDAplot(dapc_prior) + 
              p_compo_for_composite +
              patchwork::plot_layout(design = layout)

ggsave(paste0(out_prefix, "_ggDAPC_Composite.pdf"), p_combined, width=12, height=10)


# ==============================================================================
# Part B. DAPC with inferred clusters.
# ==============================================================================
cat("\n========================================================\n")
cat(">>> PART B: Unsupervised DAPC (find.clusters)...\n")
cat("========================================================\n")

max_k <- 10 
grp_res <- find.clusters(mat, max.n.clust = max_k, n.pca = round(nInd(gl)/2), 
                         choose.n.clust = FALSE, criterion = "diffNgroup")

bic_df <- data.frame(K = 1:length(grp_res$Kstat), BIC = grp_res$Kstat)
best_k <- bic_df$K[which.min(bic_df$BIC)]
cat(">>> Automatically selected K (min BIC):", best_k, "\n")

p_bic <- ggplot(bic_df, aes(x=K, y=BIC)) +
  geom_line(color="blue") +
  geom_point(size=3, shape=21, fill="white", color="blue") +
  geom_vline(xintercept = best_k, linetype="dashed", color="red") +
  annotate("text", x=best_k, y=max(bic_df$BIC), label=paste("Best K =", best_k), vjust=1, color="red") +
  theme_bw() +
  labs(title = "Value of BIC vs. Number of Clusters")

ggsave(paste0(out_prefix, "_NoPrior_BIC.pdf"), p_bic, width=8, height=6)

inferred_pop <- grp_res$grp
dapc_noprior <- dapc(mat, inferred_pop, n.pca = optim_pc_prior, n.da = best_k - 1)

p_scatter_noprior <- ggDapc(dapc_noprior) + 
  theme_bw() + 
  labs(title = paste0("DAPC (Unsupervised, K=", best_k, ")"))

ggsave(paste0(out_prefix, "_NoPrior_ggDAPC_Scatter.pdf"), p_scatter_noprior, width=8, height=6)

cat("\n>>> All tasks completed successfully!\n")