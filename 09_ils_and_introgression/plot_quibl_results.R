args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "all"
if (length(args) > 1L || !mode %in% c("all", "--heatmap", "--delta-bic")) {
  stop("Usage: Rscript plot_quibl_results.R [--heatmap|--delta-bic]")
}

if (mode %in% c("all", "--heatmap")) {
  library(devtools)
  library(quiblR)

  #install.packages("ggplot2")
  #install.packages("ape")
  #install.packages("hash")
  #install.packages("ggtree")
  #install.packages("ggpubr")
  #install.packages("dplyr")

  library("quiblR")
  library("ggplot2")
  library("ape")
  library("hash")
  library("ggtree")
  library("ggpubr")
  library("dplyr")

  largeSpeciesTree <- read_speciesTree("all_10sp.rootted2.treefile")
  largeQuiblOutput <- read_csv_quibl("testOut_renamed.csv")


  totalTrees <- sum(largeQuiblOutput$count)/length(unique(largeQuiblOutput$triplet))


  totalTrees <- sum(largeQuiblOutput$count)/length(unique(largeQuiblOutput$triplet))

  largeQuiblOutput <- mutate(largeQuiblOutput,
                             isDiscordant = as.integer(! apply(largeQuiblOutput, 1, isSpeciesTree, sTree=largeSpeciesTree)),
                             isSignificant = as.integer(apply(largeQuiblOutput, 1, testSignificance, threshold=10)),
                             totalIntrogressionFraction=(mixprop2*count*isDiscordant)/totalTrees)
  head(largeQuiblOutput)

  introgressionSummary <- getIntrogressionSummary(largeQuiblOutput,largeSpeciesTree)
  head(introgressionSummary)
  # Define the taxon display order.
  my_order <- c("Plagusia-squamosa", "Discoplax-hirtipes", "Metopograpsus-frontalis", "Chiromantes-haematocheir","Macrophthalmus-abbreviatus" ,"Chasmagnathus-convexus","Xenograpsus-testudinatus","Ilyoplax-formosensis")
  #
  # Set the taxon factor levels before plotting.
  introgressionSummary$tax1 <- factor(introgressionSummary$tax1, levels = my_order)
  introgressionSummary$tax2 <- factor(introgressionSummary$tax2, levels = my_order)

  # The factor levels determine the plot order.

  summaryMatrix <- ggplot(data = introgressionSummary, aes(tax1, tax2, fill = value))+
    geom_tile(color = "white")+
    scale_fill_gradient2(low = "white", high = "red", mid = "yellow",na.value = "grey50",
                         midpoint = max(introgressionSummary$value)/2, limit = c(0,max(introgressionSummary$value)),
                         name="Average introgression fraction") + geom_abline(slope = 1, intercept=0)+
    geom_vline(xintercept=seq(1.5,nrow(introgressionSummary)+0.5,1), alpha=0.6)+
    geom_hline(yintercept=seq(1.5,nrow(introgressionSummary)+0.5,1), alpha=0.6)+
    labs(x="", y="")+ theme(panel.grid = element_blank(),legend.position = "none")+
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))+
    scale_x_discrete(limits = rev(my_order)) +
  
    # Reverse the y-axis levels to control top-to-bottom order.
    scale_y_discrete(limits = rev(my_order)
    )

  speciesTreeSubset <- ggtree(extractTripletTree(largeSpeciesTree, unique(introgressionSummary$tax1)))

  speciesTreeSubset_down <- ggtree(extractTripletTree(largeSpeciesTree,
                                                      unique(introgressionSummary$tax1)))+ coord_flip()

  p <- ggarrange(  speciesTreeSubset, summaryMatrix,NULL, speciesTreeSubset_down,
              ncol = 2,nrow=2, heights=c(2,1), widths=c(1,2),
              align="hv",common.legend = TRUE)
  ggsave("Average_introgression_fraction.jpg", plot = p, width = 10, height = 8, dpi = 300)


}

if (mode %in% c("all", "--delta-bic")) {
  library(ggplot2)
  library(dplyr)

  # 2. Read QuIBL results.
  # This input is a CSV table from QuIBL.
  # Use the unrenamed results for the delta BIC distribution.
  data <- read.csv("testOut.csv", header = TRUE)

  # 3. Calculate delta BIC.
  # Calculate BIC2Dist minus BIC1Dist.
  data <- data %>%
    mutate(Delta_BIC = BIC2Dist - BIC1Dist)

  # 4. Plot the distribution.
  p <- ggplot(data, aes(x = Delta_BIC)) +
    # Draw a density curve.
    geom_density(fill = "#228B22", color = "#228B22", alpha = 0.1, size = 1) +
    # Show individual observations as a rug plot.
    geom_rug(color = "#228B22", sides = "b", length = grid::unit(0.05, "npc")) +
    # Mark -10 with a dashed line.
    geom_vline(xintercept = -10, linetype = "dashed", color = "darkgrey", size = 0.8) +
    # Mark zero with a solid reference line.
    geom_vline(xintercept = 0, color = "grey", size = 0.5) +
  
    # Label the axes.
    labs(x = "ΔBIC", y = "Density") +
    # Apply the figure theme.
    theme_bw() +
    theme(
      panel.grid.major = element_line(linetype = "dashed", color = "lightgrey"),
      panel.grid.minor = element_blank(),
      axis.title = element_text(size = 12, face = "plain"),
      axis.text = element_text(size = 10),
      plot.title = element_blank()
    ) +
    # Set tick breaks independently of the visible range.
    scale_x_continuous(breaks = seq(-200, 10, 100))


  p <- p + coord_cartesian(xlim = c(-150, NA))
  # Display the plot.
  print(p)

  # 5. Save the figure.
  ggsave("Delta_BIC_density_plot.jpg", p, width = 6, height = 5)
}

