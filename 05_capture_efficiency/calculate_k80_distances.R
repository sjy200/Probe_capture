library(ape)

# 1. Read the PHYLIP alignment.
# -----------------------------------------------------------
# PHYLIP alignments may use sequential or interleaved format.
# This input is configured as sequential PHYLIP.
dna <- read.dna("FcC_supermatrix.phy", format = "sequential")

# 2. Calculate Kimura two-parameter (K80) distances.
# -----------------------------------------------------------
# Use pairwise deletion for gaps and missing data.
dist_k80 <- dist.dna(dna, model = "K80", pairwise.deletion = TRUE)

# 3. Inspect and export the distances.
# -----------------------------------------------------------
# Convert the dist object to a square matrix.
dist_matrix <- as.matrix(dist_k80)

# Preview distances for the first five taxa.
print(dist_matrix[1:5, 1:5])

# Write the matrix to CSV.
write.csv(dist_matrix, "genetic_distance_K80.csv")
