# ============================================
# Plot the gene occupancy matrix.
# ============================================

library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(readr)


# ============================================
# 2. Configure input paths.
# ============================================
input_dir <- Sys.getenv("OCCUPANCY_FASTA_DIR", "select_genes_32sp")
gene_files <- list.files(path = input_dir, pattern = "\\.fas$", full.names = TRUE)
if (length(gene_files) == 0) stop("No .fas files found in the configured input directory.")
print(paste("Locus FASTA files found:", length(gene_files)))

# ============================================
# 3. Parse sequence identifiers and retain source suffixes.
# ============================================
data_list <- list()
for (file_path in gene_files) {
  gene_name <- str_remove(basename(file_path), "\\.fas$")
  lines   <- readLines(file_path, warn = FALSE)
  headers <- lines[str_detect(lines, "^>")]
  ids <- str_remove(headers, "^>")
  ids <- str_trim(str_split(ids, "\\s+", simplify = TRUE)[, 1])  # Split at whitespace while retaining the source suffix.
  if (length(ids) > 0) data_list[[gene_name]] <- ids
}

df_long <- tibble(
  Gene       = rep(names(data_list), times = lengths(data_list)),
  Species_ID = unlist(data_list)
) %>% distinct(Gene, Species_ID) %>% mutate(Status = 1)

# Inspect the distribution of source suffixes.
print(df_long %>%
  mutate(Suffix = str_extract(Species_ID, regex("\\.(ORP|contigs)$", ignore_case = TRUE))) %>%
  count(Suffix))

# ============================================
# 4. Set sample types and display names.
# ============================================
df_long <- df_long %>%
  mutate(
    Sample_Type = case_when(
      str_detect(Species_ID, "^SBRA19") &
        str_detect(Species_ID, regex("\\.contigs$", ignore_case = TRUE)) ~ "Reference",
      str_detect(Species_ID, regex("\\.ORP$",     ignore_case = TRUE))    ~ "RNA-seq",
      str_detect(Species_ID, regex("\\.contigs$", ignore_case = TRUE))    ~ "Probe_capture",
      TRUE                                                                ~ "Other"
    ),
    Species_base = str_remove(Species_ID, regex("\\.(ORP|contigs)$", ignore_case = TRUE)),
    Species_display = case_when(
      Species_base == "Pinnotheridae_species" ~ "Pinnotheridae sp.",
      Species_base == "Pinnotheridae_sp"      ~ "Arcotheres boninensis",
      Species_base == "SBRA19"                ~ "SBRA19(Chiromantes haematocheir)",
      TRUE ~ str_replace_all(Species_base, "_", " ")
    )
  )

print(table(df_long$Sample_Type))
df_long <- df_long %>% filter(Sample_Type != "Other")

# Identify the full set of plotted species and genes.
all_species <- unique(df_long$Species_display)
all_genes   <- unique(df_long$Gene)
print(paste("Species count:", length(all_species)))
print(paste("Gene count:", length(all_genes)))
# ============================================
# 5. Order rows by sample type and occupancy.
# ============================================
type_levels <- c("Probe_capture", "RNA-seq", "Reference")  # Factor order from the bottom upwards.

species_info <- df_long %>%
  group_by(Species_display, Sample_Type) %>%
  summarise(Count = n(), .groups = "drop") %>%
  mutate(Sample_Type = factor(Sample_Type, levels = type_levels)) %>%
  arrange(Sample_Type, Count)

species_order <- species_info$Species_display

gene_order <- df_long %>%
  group_by(Gene) %>% summarise(Count = n(), .groups = "drop") %>%
  arrange(desc(Count)) %>% pull(Gene)

df_plot <- df_long %>%  # Apply the species and gene display orders.
  mutate(
    Species_display = factor(Species_display, levels = species_order),
    Gene            = factor(Gene, levels = gene_order)
  )
# ============================================
# 6. Draw the matrix with source-colored species labels.
# ============================================
plot_width  <- ifelse(length(all_genes) > 500, 15, 10)
x_axis_text <- if (length(all_genes) > 100) element_blank() else
  element_text(angle = 90, vjust = 0.5, hjust = 1, size = 5)

type_colors <- c(
  "Reference"     = "#B2182B",
  "Probe_capture" = "#2166AC",
  "RNA-seq"       = "#E64B35"
)

stopifnot(identical(species_info$Species_display, levels(df_plot$Species_display)))
y_label_colors <- unname(type_colors[as.character(species_info$Sample_Type)])

p <- ggplot(df_plot, aes(x = Gene, y = Species_display)) +
  geom_tile(fill = "#3C5488B2") +
  geom_tile(aes(fill = Sample_Type), alpha = 0) +
  scale_fill_manual(
  values   = type_colors,
  name     = "Sample Type",
  breaks   = c("Reference", "RNA-seq", "Probe_capture"),  # Legend order from top to bottom.
  guide    = guide_legend(override.aes = list(alpha = 1))
	) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  theme_bw() +
  theme(
    axis.text.x  = x_axis_text,
    axis.text.y  = element_text(size = 8, face = "italic", colour = y_label_colors),
    axis.ticks   = element_blank(),
    panel.grid   = element_blank(),
    panel.border = element_rect(colour = "black", linewidth = 1),
    plot.title   = element_text(hjust = 0.5, face = "bold"),
    legend.position = "right"
  ) +
  labs(title = "Gene Occupancy Matrix", x = "Genes", y = "Species")

# ============================================
# 7. Save the plot and tables.
# ============================================
ggsave("Gene_Occupancy_Matrix_new.jpg", p, width = plot_width, height = 10, dpi = 300)
ggsave("Gene_Occupancy_Matrix_new.pdf", p, width = plot_width, height = 10)

species_stats <- df_long %>%
  group_by(Species_display, Species_ID, Sample_Type) %>%
  summarise(Gene_Count = n(),
            Occupancy_Rate = paste0(round(n()/length(all_genes)*100, 2), "%"),
            .groups = "drop") %>%
  arrange(Sample_Type, desc(Gene_Count))
write_csv(species_stats, "Species_Gene_Occupancy_Stats.csv")

matrix_wide <- df_long %>%
  select(Species_display, Gene, Status) %>%
  pivot_wider(names_from = Gene, values_from = Status, values_fill = 0)
write_csv(matrix_wide, "Gene_Presence_Absence_Matrix.csv")

print("Occupancy analysis complete.")