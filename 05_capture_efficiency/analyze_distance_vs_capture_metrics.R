# ============================================
# Associations between genetic distance, on-target rate and gene recovery.
# ============================================

library(ggplot2)
library(dplyr)
library(readr)
library(stringr)
library(ggpubr)  # Annotate correlations and P values.

# Choose the reference species in the distance matrix.
target_ref_species <- "Chiromantes_haematocheir"

# ============================================
# 1. Read input data.
# ============================================

# Read the species-level metadata.
meta_df <- read_csv("filteredfasta_sequence_counts.csv", show_col_types = FALSE)

# Read the distance matrix with row names in the first column.
dist_df <- read.csv("genetic_distance_K80.csv", row.names = 1, check.names = FALSE)

# ============================================
# 2. Clean and select .contigs and .ORP samples.
# ============================================

# 2.1. Prepare species-level statistics.
# Keep identifiers ending in .contigs or .ORP.
meta_filtered <- meta_df %>%
  # Select the two sample suffixes.
  filter(str_detect(species, "\\.(contigs|ORP)$")) %>% 
  mutate(
    # Strip percent signs and convert to numeric values.
    Gene_Recovery_Rate = as.numeric(str_remove(Gene_Recovery_Rate, "%")),
    On_Target_Rate     = as.numeric(str_remove(On_Target_Rate, "%")),
    
    # Create a taxon key for joining the tables.
    # Remove the source suffix from the taxon identifier.
    Match_Name = str_remove(species, "\\.(contigs|ORP)$")
  )

# 2.2. Prepare the genetic distances.
# Remove the source suffix from the matrix column and row names.
# Use the same suffix rule as for the metadata.
clean_dist_names <- str_remove(colnames(dist_df), "\\.(contigs|ORP)$")
colnames(dist_df) <- clean_dist_names
rownames(dist_df) <- clean_dist_names 

# Normalize the reference identifier.
# Allow the reference ID with or without a source suffix.
clean_ref_species <- str_remove(target_ref_species, "\\.(contigs|ORP)$")

# Verify that the normalized reference is represented.
if (!clean_ref_species %in% colnames(dist_df)) {
  stop(paste("Reference taxon not found in the distance matrix:", clean_ref_species))
}

# Extract distances from the reference to each taxon.
dist_subset <- data.frame(
  Match_Name = rownames(dist_df),
  Genetic_Distance = dist_df[, clean_ref_species]
)

# Prepare the tables for joining on taxon name.
# combined_data <- inner_join(meta_filtered, dist_subset, by = "Match_Name")

# ============================================
# 3. Join metadata and distances.
# ============================================

# Attach distances to samples with matching taxa.
plot_data <- left_join(meta_filtered, dist_subset, by = "Match_Name")

# Drop records without a matched distance.
plot_data <- plot_data %>% filter(!is.na(Genetic_Distance))

# Report how many matched samples are plotted.
print(paste("Samples included in the plots:", nrow(plot_data)))

# ============================================
# 4. Define the plotting function.
# ============================================

draw_correlation_plot <- function(data, y_col, y_label, output_filename) {
  
  p <- ggplot(data, aes(x = Genetic_Distance, y = .data[[y_col]])) +
    # Plot the observations.
    geom_point(color = "black", size = 3, alpha = 0.7) +
    
    # Fit a linear regression and show its confidence band.
    geom_smooth(method = "lm", color = "#E76BF3", fill = "lightgray") +
    
    # Annotate the correlation and P value.
    stat_cor(method = "pearson", 
             label.x.npc = "left", 
             label.y.npc = "bottom",
             size = 5) +
    
    theme_classic(base_size = 15) +
    
    # Label the axes and omit the title.
    labs(
      x = paste("Genetic Distance (K80) from Reference"),
      y = y_label,
      title = NULL  # No plot title.
    ) +
    theme(
      axis.text = element_text(color = "black")
    )
  
  # Save the plot.
  ggsave(output_filename, p, width = 7, height = 6, dpi = 300)
  print(paste("Saved plot:", output_filename))
}

# ============================================
# 5. Generate the plots.
# ============================================

# Plot genetic distance against on-target rate.
draw_correlation_plot(
  data = plot_data, 
  y_col = "On_Target_Rate", 
  y_label = "On-target Rate (%)", 
  output_filename = "Correlation_OnTarget_ContigsOnly_allsp.jpg"
)

# Plot genetic distance against gene recovery rate.
draw_correlation_plot(
  data = plot_data, 
  y_col = "Gene_Recovery_Rate", 
  y_label = "Gene Recovery Rate (%)", 
  output_filename = "Correlation_GeneRecovery_ContigsOnly_allsp.jpg"
)

# Export the joined analysis table.
write_csv(plot_data, "Data_Contigs_Correlation.csv")