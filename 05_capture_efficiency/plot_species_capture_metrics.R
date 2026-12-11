# ============================================
# Gene Recovery & On-target Rate Barplot
# SBRA19 highlighted as Reference
# (Transcriptome On-target Rate set to 0 to maintain bar width)
# ============================================

library(ggplot2)
library(dplyr)
library(readr)
library(stringr)
library(tidyr)

# 1. Read the species-level statistics.
df <- read_csv("filteredfasta_sequence_counts.csv")

df <- df %>%
  mutate(
    Gene_Recovery_Rate = as.numeric(str_remove(Gene_Recovery_Rate, "%")),
    On_Target_Rate     = as.numeric(str_remove(On_Target_Rate, "%"))
  )

# 2. Classify samples by source.
df <- df %>%
  mutate(
    Type = case_when(
      species == "Chiromantes_haematocheir" ~ "Ref",
      str_ends(species, ".ORP") ~ "Transcriptome",
      str_ends(species, ".contigs") ~ "Probe_capture"
    ),
    Species_plot = str_remove(species, "\\.(ORP|contigs)$"),
    is_reference = species == "Chiromantes_haematocheir"
  )

# 3. Set the display order.
# Select and sort transcriptome samples.
df_orp <- df %>%
  filter(Type == "Transcriptome") %>% 
  arrange(Gene_Recovery_Rate)

# Select and sort probe-capture samples.
df_contigs <- df %>%
  filter(Type == "Probe_capture") %>%
  arrange(On_Target_Rate)

# Select reference samples.
df_sbra <- df %>%
  filter(Type == "Ref")

df_plot <- bind_rows(df_orp, df_contigs, df_sbra) %>%
  mutate(
    Species_plot = factor(Species_plot, levels = Species_plot),
    Type = factor(Type, levels = c("Probe_capture", "Transcriptome", "Ref"))
  )

# 4. Reshape and handle unavailable metrics.
df_long <- df_plot %>%
  select(
    Species_plot, Type, is_reference,
    Gene_Recovery_Rate, On_Target_Rate
  ) %>%
  pivot_longer(
    cols = c(Gene_Recovery_Rate, On_Target_Rate),
    names_to = "Metric",
    values_to = "Value"
  ) %>%
  # Set transcriptome on-target rates to zero for the figure.
  # Reserve a bar position so recovery bars keep the same width.
  mutate(Value = ifelse(Type == "Transcriptome" & Metric == "On_Target_Rate", 0, Value))

# 5. Scale the secondary axis.
# Use the maxima of the two metrics to calculate the scale factor.
max_recovery <- max(df_long$Value[df_long$Metric == "Gene_Recovery_Rate"], na.rm = TRUE)
max_ontarget <- max(df_long$Value[df_long$Metric == "On_Target_Rate"], na.rm = TRUE)
scale_factor <- max_recovery / max_ontarget

df_long <- df_long %>%
  mutate(
    Value_scaled = ifelse(
      Metric == "On_Target_Rate",
      Value * scale_factor,
      Value
    )
  )

# 6. Plot the metrics.
p <- ggplot(
  df_long,
  aes(
    x = Species_plot,
    y = Value_scaled,
    fill = Metric
  )
) +
  # Dodge both metric levels to keep a uniform bar width.
  geom_col(
    position = position_dodge(width = 0.8),
    width = 0.7
  ) +

  # Dual y axes
  scale_y_continuous(
    name = "Gene Recovery Rate (%)",
    sec.axis = sec_axis(
      ~ . / scale_factor,
      name = "On-target Rate (%)"
    )
  ) +

  # Metric colors
  scale_fill_manual(
    values = c(
      Gene_Recovery_Rate = "#40B0A6",
      On_Target_Rate    = "#FFBE6A"
    ),
    labels = c(
      Gene_Recovery_Rate = "Gene Recovery Rate",
      On_Target_Rate    = "On-target Rate"
    )
  ) +

  # Facet by sample type.
  facet_grid(
    . ~ Type,
    scales = "free_x",
    space  = "free_x"
  ) +

  theme_classic(base_size = 18) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1
    ),
    legend.title = element_blank(),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5),
    plot.margin = margin(t = 1, r = 1, b = 3, l = 1, unit = "cm"),
    strip.background = element_rect(
      color = "black",     
      fill = NA,           
      linewidth = 1.5      
    ),
    panel.spacing = unit(0.5, "cm") 
  ) +
  labs(
    x = "Species"
  )

# 7. Save the figure.
# Export the plot to the named JPEG.
ggsave(
  "Gene_Recovery_OnTarget_UniformWidth.jpg",
  p,
  width = 20,
  height = 15,
  dpi = 300     
)