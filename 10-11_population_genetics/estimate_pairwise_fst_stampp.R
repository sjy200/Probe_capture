# ============================================================
# Pairwise population FST and bootstrap P values
# Read VCF genotypes and estimate pairwise FST.
# ============================================================
my_lib <- Sys.getenv("STUDY_R_LIB", "")

# Prepend the configured R package library.
.libPaths(c(my_lib, .libPaths()))

library(vcfR)
library(adegenet)
library(StAMPP)

# 1. Set input and output paths.
vcf_file <- Sys.getenv("FST_VCF", "final_clean_dataset.recode.vcf")
out_dir <- Sys.getenv("FST_OUTPUT_DIR", "06_FST_less")

# 2. Read the VCF.
print(paste("Reading VCF:", vcf_file))
vcf <- read.vcfR(vcf_file, verbose = FALSE)

# 3. Convert to a memory-efficient genlight object.
print("Converting to a genlight object.")
gl <- vcfR2genlight(vcf)

# ============================================================
# 4. Assign population membership.
# ============================================================
# An alternative for IDs such as AM_01 is to use the prefix as the population.
# The alternative extracts the part before the first underscore.
# pop_names <- sub("_.*", "", indNames(gl))

# The active analysis loads population membership from a mapping file.
# Use the mapping file when sample IDs do not encode population membership.
pop_map <- read.table(Sys.getenv("POP_MAP", "pop.map"), header=FALSE)
# Column 1 is the sample ID and column 2 is the population.
pop_names <- pop_map$V2[match(indNames(gl), pop_map$V1)]

# Assign the population labels to the genlight object.
pop(gl) <- pop_names

print("Population sample counts:")
print(table(pop(gl)))

# ============================================================
# 5. Estimate pairwise FST and P values.
# ============================================================
# Use the bootstrap setting in the stamppFst call below.
# percent = 95 specifies 95 percent confidence intervals.
print("Estimating FST and bootstrap P values. Runtime depends on SNP count.")

# stamppFst estimates Weir and Cockerham FST and handles missing genotypes.
fst_results <- stamppFst(gl, nboots = 10000, percent = 95, nclusters = 20)

# ============================================================
# 6. Export result matrices.
# ============================================================
fst_matrix <- fst_results$Fsts
p_value_matrix <- fst_results$Pvalues

# Output paths
out_fst <- file.path(out_dir, "Global_Pairwise_Fst_Matrix.csv")
out_pval <- file.path(out_dir, "Global_Pairwise_Pvalue_Matrix.csv")

write.csv(fst_matrix, out_fst)
write.csv(p_value_matrix, out_pval)

print("FST analysis complete.")
print(paste("FST matrix saved to:", out_fst))
print(paste("P-value matrix saved to:", out_pval))

# Preview the result.
print("P-value matrix:")
print(p_value_matrix)