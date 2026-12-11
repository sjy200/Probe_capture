# ============================================
# Correlations of library data size with probe-capture efficiency and gene recovery.
# ============================================

library(ggplot2)
library(dplyr)
library(readr)
library(stringr)
library(ggpubr)  # Annotate Pearson R and P values.

# ============================================
# 1. Read the statistics table.
# ============================================
# Load the combined CSV.
df_raw <- read_csv("all_stat.csv", show_col_types = FALSE)

# ============================================
# 2. Clean the probe-capture subset.
# ============================================
plot_data <- df_raw %>%
  # Select rows with Data_Source equal to Probe_capture.
  filter(Data_Source == "Probe_capture") %>%
  mutate(
    # Strip percent signs and convert to numeric values.
    Gene_Recovery_Rate = as.numeric(str_remove(Gene_Recovery_Rate, "%")),
    On_Target_Rate     = as.numeric(str_remove(On_Target_Rate, "%")),
    # Convert library size to a numeric value.
    Total_Data_Size_GB = as.numeric(Total_Data_Size_GB)
  ) %>%
  # Exclude rows with missing values in the plotted fields.
  filter(!is.na(Total_Data_Size_GB), !is.na(Gene_Recovery_Rate), !is.na(On_Target_Rate))

# Report the number of samples analyzed.
print(paste("Probe-capture samples analyzed:", nrow(plot_data)))

# ============================================
# 3. Define the plotting function.
# ============================================
draw_data_size_correlation <- function(data, y_col, y_label, output_filename) {
  
  p <- ggplot(data, aes(x = Total_Data_Size_GB, y = .data[[y_col]])) +
    # Plot the observations.
    geom_point(color = "black", size = 3, alpha = 0.7) +
    
    # Fit a linear regression and show its confidence band.
    # Use the specified magenta line color.
    geom_smooth(method = "lm", color = "#E76BF3", fill = "lightgray") +
    
    # Annotate the Pearson correlation and P value.
    stat_cor(method = "pearson", 
             label.x.npc = "left", 
             label.y.npc = "top",  # Place the annotation above the points.
             size = 5) +
    
    theme_classic(base_size = 15) +
    
    # Label the axes.
    labs(
      x = "Total Data Size (GB)",
      y = y_label,
      title = NULL
    ) +
    theme(
      axis.text = element_text(color = "black"),
      panel.grid.major = element_line(color = "grey95")  # Use a light major grid.
    )
  
  # Save the plot.
  ggsave(output_filename, p, width = 7, height = 6, dpi = 300)
  print(paste("Saved plot:", output_filename))
}

# ============================================
# 4. Generate the plots.
# ============================================

# Plot library size against on-target rate.
draw_data_size_correlation(
  data = plot_data, 
  y_col = "On_Target_Rate", 
  y_label = "On-target Rate (%)", 
  output_filename = "Correlation_Size_vs_OnTarget.jpg"
)

# Plot library size against gene recovery rate.
draw_data_size_correlation(
  data = plot_data, 
  y_col = "Gene_Recovery_Rate", 
  y_label = "Gene Recovery Rate (%)", 
  output_filename = "Correlation_Size_vs_GeneRecovery.jpg"
)

# Export the cleaned input subset.
write_csv(plot_data, "Probe_capture_Stat_Clean.csv")
