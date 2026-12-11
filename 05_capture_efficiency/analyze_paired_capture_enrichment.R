#!/usr/bin/env Rscript
# ============================================================================
# analyze_paired_capture_enrichment.R
# ----------------------------------------------------------------------------
# Paired enrichment, fold-change and regression plots for the captured libraries.
#
#
#   A  paired dot plot  : non-captured -> captured on-target rate (%)
#   B  fold enrichment  : captured / non-captured per species (log2 axis)
#   C  captured vs non-captured : 1:1 line + OLS fit with 95% CI band
#
# Input: on_target_rates_summary.txt from the kallisto working directory.
# Outputs  figures_R/Fig_on_target_enrichment_R.{pdf,png}
#          results_R/on_target_statistics_R.csv
#
# Usage: Rscript analyze_paired_capture_enrichment.R
# ============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
  library(scales)
})

# ---------------------------------------------------------------------------
# paths
# ---------------------------------------------------------------------------
work_dir <- getwd()


raw_path <- Sys.getenv("ON_TARGET_SUMMARY", file.path(work_dir, "subsample_trinity_test", "kallisto_on_target", "on_target_rates_summary.txt"))
fig_dir <- file.path(work_dir, "figures_R")
res_dir <- file.path(work_dir, "results_R")
dir.create(fig_dir, showWarnings = FALSE)
dir.create(res_dir, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# style (mirrors the Python script / reference figure)
# ---------------------------------------------------------------------------
MAGENTA   <- "#D45DD4"
GREY_PT   <- "#6E6E6E"
GREY_OPEN <- "#8A8A8A"
CONNECTOR <- "#C9C9C9"
RIBBON    <- "#DCDCDC"
GUIDE     <- "#9E9E9E"
INK       <- "#000000"
SOFT_INK  <- "#3D3D3D"

PT <- 1 / .pt   # ggplot geom_text size is in mm; convert from points

theme_paper <- function() {
  theme_classic(base_size = 9.2, base_family = "Arial") +
    theme(
      axis.line        = element_line(linewidth = 0.67, colour = INK),
      axis.ticks       = element_line(linewidth = 0.53, colour = INK),
      axis.ticks.length = unit(3.4, "pt"),
      axis.text        = element_text(size = 9.2, colour = INK),
      axis.title       = element_text(size = 10.6, colour = INK),
      panel.background = element_rect(fill = "white", colour = NA),
      plot.background  = element_rect(fill = "white", colour = NA),
      plot.margin      = margin(10, 5, 3, 3),
      legend.position  = "none"
    )
}

# ---------------------------------------------------------------------------
# data
# ---------------------------------------------------------------------------
raw <- read.delim(raw_path, check.names = FALSE, stringsAsFactors = FALSE)
names(raw)[1] <- "sample"

raw <- raw %>%
  mutate(
    species = gsub("_", " ", sample),
    type    = Type,
    rate    = 100 * n_pseudoaligned / n_processed
  )

w <- raw %>%
  select(species, type, rate) %>%
  pivot_wider(names_from = type, values_from = rate) %>%
  arrange(desc(uncaptured)) %>%
  mutate(y = rev(seq_len(n())), delta = captured - uncaptured,
         fold = captured / uncaptured)

n <- nrow(w)

# ---------------------------------------------------------------------------
# statistics
# ---------------------------------------------------------------------------
tt <- t.test(w$captured, w$uncaptured, paired = TRUE)
wt <- suppressWarnings(wilcox.test(w$captured, w$uncaptured, paired = TRUE, exact = TRUE))
lg <- log(w$fold)
gm <- exp(mean(lg))
gm_se <- sd(lg) / sqrt(n)
gm_ci <- exp(mean(lg) + c(-1, 1) * qt(0.975, n - 1) * gm_se)
fit <- lm(captured ~ uncaptured, data = w)
fs <- summary(fit)
slope_ci <- confint(fit, "uncaptured", level = 0.95)

cat("=============================================================\n")
cat("On-target rate, captured vs non-captured (paired, n =", n, ")\n")
cat("=============================================================\n")
cat(sprintf("uncaptured : %.2f%% (SD %.2f, range %.2f-%.2f)\n",
            mean(w$uncaptured), sd(w$uncaptured), min(w$uncaptured), max(w$uncaptured)))
cat(sprintf("captured   : %.2f%% (SD %.2f, range %.2f-%.2f)\n",
            mean(w$captured), sd(w$captured), min(w$captured), max(w$captured)))
cat(sprintf("delta      : %+.2f pp (95%% CI %.2f to %.2f)\n",
            tt$estimate, tt$conf.int[1], tt$conf.int[2]))
cat(sprintf("paired t   : t(%d) = %.2f, p = %.3g\n", tt$parameter, tt$statistic, tt$p.value))
cat(sprintf("wilcoxon   : W = %.0f, p = %.4g\n", wt$statistic, wt$p.value))
cat(sprintf("fold       : geometric mean %.2fx (95%% CI %.2f-%.2f), range %.2f-%.2f\n",
            gm, gm_ci[1], gm_ci[2], min(w$fold), max(w$fold)))
cat(sprintf("lm         : slope %.2f (95%% CI %.2f to %.2f), R2 = %.2f\n",
            coef(fit)[2], slope_ci[1], slope_ci[2], fs$r.squared))

stats_out <- data.frame(
  metric = c("n_species_pairs", "on_target_uncaptured", "on_target_captured",
             "delta_on_target", "delta_ci_low", "delta_ci_high", "paired_t", "paired_t_p",
             "wilcoxon_W", "wilcoxon_p", "fold_geomean", "fold_ci_low", "fold_ci_high",
             "fold_min", "fold_max", "lm_slope", "lm_slope_low", "lm_slope_high", "lm_r2"),
  value = c(n, mean(w$uncaptured), mean(w$captured),
            tt$estimate, tt$conf.int[1], tt$conf.int[2], tt$statistic, tt$p.value,
            wt$statistic, wt$p.value, gm, gm_ci[1], gm_ci[2],
            min(w$fold), max(w$fold), coef(fit)[2], slope_ci[1], slope_ci[2], fs$r.squared)
)
write.csv(stats_out, file.path(res_dir, "on_target_statistics_R.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# shared y axis (species rows, numeric positions 1..n)
# ---------------------------------------------------------------------------
y_breaks <- w$y
y_labels <- function(b) parse(text = sprintf("italic('%s')", w$species[match(b, w$y)]))
y_limits <- c(0.35, n + 1.45)

# ---------------------------------------------------------------------------
# A -- paired dot plot
# ---------------------------------------------------------------------------
pA <- ggplot(w, aes(y = y)) +
  geom_segment(aes(x = uncaptured, xend = captured, yend = y),
               colour = CONNECTOR, linewidth = 0.38) +
  geom_point(aes(x = uncaptured), shape = 21, size = 2.15, stroke = 0.42,
             fill = "white", colour = GREY_OPEN) +
  geom_point(aes(x = captured), shape = 16, size = 2.05, colour = MAGENTA) +
  annotate("point", x = 0.7, y = n + 1.15, shape = 21, size = 2.0, stroke = 0.42,
           fill = "white", colour = GREY_OPEN) +
  annotate("text", x = 1.7, y = n + 1.15, label = "non-captured", hjust = 0,
           size = 7.4 * PT, colour = SOFT_INK) +
  annotate("point", x = 0.7, y = n + 0.62, shape = 16, size = 1.95, colour = MAGENTA) +
  annotate("text", x = 1.7, y = n + 0.62, label = "captured", hjust = 0,
           size = 7.4 * PT, colour = SOFT_INK) +
  annotate("text", x = -Inf, y = Inf, label = "A", hjust = 1.25, vjust = -0.45,
           size = 16.5 * PT, fontface = "bold") +
  scale_x_continuous(limits = c(0, 25), breaks = seq(0, 25, 5),
                     labels = function(b) ifelse(b %% 10 == 0, b, ""),
                     expand = expansion(mult = 0)) +
  scale_y_continuous(limits = y_limits, breaks = y_breaks, labels = y_labels,
                     expand = expansion(mult = 0)) +
  labs(x = "On-target rate (%)", y = NULL) +
  coord_cartesian(clip = "off") +
  theme_paper() +
  theme(axis.text.y = element_text(size = 8.4, colour = INK))

# ---------------------------------------------------------------------------
# B -- fold enrichment
# ---------------------------------------------------------------------------
pB <- ggplot(w, aes(y = y)) +
  geom_vline(xintercept = 1, colour = "#C4C4C4", linewidth = 0.32) +
  geom_vline(xintercept = gm, colour = "#E7B7E7", linewidth = 0.32, linetype = "22") +
  geom_segment(aes(x = 1, xend = fold, yend = y), colour = CONNECTOR, linewidth = 0.36) +
  geom_point(aes(x = fold), shape = 16, size = 2.0, colour = MAGENTA) +
  geom_text(aes(x = fold, label = sprintf("%.2f\u00d7", fold)), hjust = -0.32,
            size = 7.2 * PT, colour = SOFT_INK) +
  annotate("text", x = gm, y = n + 1.35, label = sprintf("GM %.2f\u00d7", gm),
           size = 7.4 * PT, colour = "#B24FB2") +
  annotate("text", x = 0.94, y = Inf, label = "B", hjust = 1.55, vjust = -0.45,
           size = 16.5 * PT, fontface = "bold") +
  scale_x_continuous(trans = "log2", limits = c(0.94, 4.2), breaks = c(1, 2, 3, 4),
                     labels = paste0("\u00d7", 1:4), expand = expansion(mult = 0)) +
  scale_y_continuous(limits = y_limits, breaks = y_breaks,
                     labels = function(b) rep("", length(b)),
                     expand = expansion(mult = 0)) +
  labs(x = "Fold enrichment (\u00d7)", y = NULL) +
  coord_cartesian(clip = "off") +
  theme_paper() +
  theme(plot.margin = margin(10, 16, 3, 3),
        axis.text.x = element_text(size = 8.6),
        axis.line.y = element_line(linewidth = 0.67, colour = INK),
        axis.ticks.y = element_line(linewidth = 0.53, colour = INK))

# ---------------------------------------------------------------------------
# C -- captured vs non-captured
# ---------------------------------------------------------------------------
note <- sprintf("slope = %.2f", coef(fit)[2])
note2 <- sprintf("95%% CI %.2f\u2013%.2f", slope_ci[1], slope_ci[2])
note3 <- sprintf("R\u00b2 = %.2f; %d/%d above 1:1", fs$r.squared, sum(w$captured > w$uncaptured), n)

pC <- ggplot(w, aes(x = uncaptured, y = captured)) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, level = 0.95,
              colour = MAGENTA, fill = RIBBON, linewidth = 0.75, alpha = 1,
              fullrange = FALSE) +
  geom_abline(slope = 1, intercept = 0, colour = GUIDE, linewidth = 0.35, linetype = "22") +
  geom_point(shape = 21, size = 2.5, fill = GREY_PT, colour = "black", stroke = 0.28) +
  annotate("text", x = 20.2, y = 18.2, label = "1:1", size = 7.8 * PT, colour = GUIDE) +
  annotate("text", x = 8.2, y = 5.2, label = note, hjust = 0, size = 7.4 * PT, colour = SOFT_INK) +
  annotate("text", x = 8.2, y = 3.8, label = note2, hjust = 0, size = 7.4 * PT, colour = SOFT_INK) +
  annotate("text", x = 8.2, y = 2.4, label = note3, hjust = 0, size = 7.4 * PT, colour = SOFT_INK) +
  annotate("text", x = -Inf, y = Inf, label = "C", hjust = 1.25, vjust = -0.45,
           size = 16.5 * PT, fontface = "bold") +
  scale_x_continuous(limits = c(0, 25), breaks = seq(0, 25, 5), expand = expansion(mult = 0)) +
  scale_y_continuous(limits = c(0, 25), breaks = seq(0, 25, 5), expand = expansion(mult = 0)) +
  labs(x = "Non-captured rate (%)", y = "Captured rate (%)") +
  coord_cartesian(clip = "off") +
  theme_paper()

# ---------------------------------------------------------------------------
# assemble and save
# ---------------------------------------------------------------------------
fig <- pA + pB + pC + plot_layout(widths = c(1.08, 0.74, 1.30))

fig_w <- 7.389   # 532 pt
fig_h <- 2.889   # 208 pt

ggsave(file.path(fig_dir, "Fig_on_target_enrichment_R.pdf"), fig,
       width = fig_w, height = fig_h, device = cairo_pdf, bg = "white")

# write the PNG through a temporary file: the viewer may hold the old copy open
png_tmp <- file.path(fig_dir, "Fig_on_target_enrichment_R.part.png")
ggsave(png_tmp, fig, width = fig_w, height = fig_h, dpi = 600,
       device = ragg::agg_png, bg = "white")
if (!file.rename(png_tmp, file.path(fig_dir, "Fig_on_target_enrichment_R.png"))) {
  file.copy(png_tmp, file.path(fig_dir, "Fig_on_target_enrichment_R.png"), overwrite = TRUE)
  unlink(png_tmp)
}

cat("\nwrote:\n  ", file.path(fig_dir, "Fig_on_target_enrichment_R.pdf"),
    "\n  ", file.path(fig_dir, "Fig_on_target_enrichment_R.png"), "\n", sep = "")
