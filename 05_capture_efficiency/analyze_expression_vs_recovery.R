#!/usr/bin/env Rscript
# =============================================================================
#  Gene expression (TPM) vs. recovery rate  --  analysis + publication figures
#
#  Input : TPM_recovery261029/expression_vs_recovery.txt
#          columns: locus | TPM | recovered_species | recovery_rate
#          recovery_rate = recovered_species / 19 (the dataset covers 19 species)
#
#  Output: figures/Fig1_expression_vs_recovery.{png,pdf}          main figure
#          figures/FigS1_expression_and_recovery_distributions.{png,pdf}
#          tables/table_correlations.csv
#          tables/table_lm_coefficients.csv
#          tables/table_binomial_glm.csv
#          tables/table_recovery_by_TPM_decile.csv
#          results_summary.txt
#
#  Run   : Rscript analyze_expression_vs_recovery.R [input_file]
# The default input and all outputs are relative to the working directory.
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(scales)
  library(ragg)       # high-resolution PNG device
  library(patchwork)  # multi-panel assembly
})

# ---------------------------------------------------------------- paths ------
# Set the output root to the current analysis working directory.
script_dir <- getwd()





cli_args   <- commandArgs(trailingOnly = TRUE)
input_file <- if (length(cli_args) >= 1) {
  cli_args[1]
} else {
  file.path(script_dir, "TPM_recovery261029", "expression_vs_recovery.txt")
}
stopifnot(file.exists(input_file))

fig_dir <- file.path(script_dir, "figures")
tab_dir <- file.path(script_dir, "tables")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)

# --------------------------------------------------------------- style -------
# Publication style following the reference figures: classic L-shaped axes,
# no grid, large axis titles, grey points, magenta fit line, light-grey CI.
COL_POINT  <- "grey25"
COL_FIT    <- "#D65CD6"
COL_RIBBON <- "grey86"
COL_BAR    <- "grey45"
COL_TEAL   <- "#3EA9A0"
FIT_LW     <- 1.5
BASE_SIZE  <- 15

theme_paper <- function(base_size = BASE_SIZE) {
  theme_classic(base_size = base_size) +
    theme(
      axis.line         = element_line(colour = "black", linewidth = 1.0),
      axis.ticks        = element_line(colour = "black", linewidth = 1.0),
      axis.ticks.length = unit(4, "pt"),
      axis.text         = element_text(colour = "black", size = base_size - 2),
      axis.title.x      = element_text(margin = margin(t = 8)),
      axis.title.y      = element_text(margin = margin(r = 8)),
      plot.tag          = element_text(size = base_size + 1, face = "bold"),
      plot.tag.position = c(0, 1),
      plot.margin       = margin(10, 14, 8, 8)
    )
}

x_lab <- expression("Gene Expression (" * log[10] * "(TPM + 0.01))")

# ---------------------------------------------------------------- data -------
dat <- read.delim(input_file, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(all(c("locus", "TPM", "recovered_species", "recovery_rate") %in% names(dat)))

dat <- dat[complete.cases(dat[, c("TPM", "recovery_rate")]), ]
dat <- dat[dat$TPM >= 0, ]

N_species_total <- max(dat$recovered_species)   # 19 species
PSEUDOCOUNT     <- 0.01                         # keeps TPM = 0 on the log scale

dat <- dat %>%
  mutate(
    recovery_pct = recovery_rate * 100,
    logTPM       = log10(TPM + PSEUDOCOUNT)
  )

cat(sprintf("Loci analysed: %d (TPM = 0: %d); log10(TPM + %.2f) range %.2f to %.2f\n",
            nrow(dat), sum(dat$TPM == 0), PSEUDOCOUNT,
            min(dat$logTPM), max(dat$logTPM)))

# ------------------------------------------------------------ statistics -----
# Expression is strongly right-skewed, so the model uses log10(TPM).
fit <- lm(recovery_rate ~ logTPM, data = dat)
sm  <- summary(fit)

pear <- cor.test(dat$logTPM, dat$recovery_rate, method = "pearson")
spea <- suppressWarnings(cor.test(dat$TPM, dat$recovery_rate,
                                  method = "spearman", exact = FALSE))

# robustness check: recovery_rate is a proportion of 19 species
glm_bin <- glm(cbind(recovered_species, N_species_total - recovered_species) ~ logTPM,
               family = quasibinomial, data = dat)

ci_fit <- confint(fit)
ci_r   <- pear$conf.int

cor_tab <- data.frame(
  test      = c("Pearson (log10 TPM)", "Spearman (raw TPM)"),
  estimate  = c(unname(pear$estimate), unname(spea$estimate)),
  statistic = c(unname(pear$statistic), unname(spea$statistic)),
  df        = c(pear$parameter, NA),
  p_value   = c(pear$p.value, spea$p.value),
  ci_low    = c(ci_r[1], NA),
  ci_high   = c(ci_r[2], NA),
  n         = nrow(dat)
)

coef_tab <- data.frame(
  term       = names(coef(fit)),
  estimate   = unname(coef(fit)),
  std_error  = unname(coef(sm)[, 2]),
  t_value    = unname(coef(sm)[, 3]),
  p_value    = unname(coef(sm)[, 4]),
  ci_low     = unname(ci_fit[, 1]),
  ci_high    = unname(ci_fit[, 2])
)
coef_tab$interpretation <- c(
  "mean recovery rate where log10(TPM + 0.01) = 0",
  "change in recovery rate per 10-fold increase in TPM"
)

glm_sm  <- summary(glm_bin)
glm_tab <- data.frame(
  term       = names(coef(glm_bin)),
  log_odds   = unname(coef(glm_bin)),
  std_error  = unname(glm_sm$coefficients[, 2]),
  p_value    = unname(glm_sm$coefficients[, 4]),
  odds_ratio = exp(unname(coef(glm_bin)))
)

# TPM deciles: shape of the relationship across the expression range
dat <- dat %>% mutate(decile = ntile(TPM, 10))

dec_tab <- dat %>%
  group_by(decile) %>%
  summarise(n              = n(),
            TPM_min        = min(TPM),
            TPM_max        = max(TPM),
            logTPM_mean    = mean(logTPM),
            recovery_mean  = mean(recovery_pct),
            recovery_se    = sd(recovery_pct) / sqrt(n()),
            .groups = "drop") %>%
  mutate(recovery_ci = qt(0.975, df = n - 1) * recovery_se)

write.csv(cor_tab,  file.path(tab_dir, "table_correlations.csv"), row.names = FALSE)
write.csv(coef_tab, file.path(tab_dir, "table_lm_coefficients.csv"), row.names = FALSE)
write.csv(glm_tab,  file.path(tab_dir, "table_binomial_glm.csv"), row.names = FALSE)
write.csv(dec_tab,  file.path(tab_dir, "table_recovery_by_TPM_decile.csv"), row.names = FALSE)

# ------------------------------------------------------------ fitted grid ----
x_rng <- range(dat$logTPM)
grid  <- data.frame(logTPM = seq(x_rng[1], x_rng[2], length.out = 300))
band  <- predict(fit, newdata = grid, interval = "confidence", level = 0.95)
grid$fit <- band[, "fit"] * 100
grid$lwr <- band[, "lwr"] * 100
grid$upr <- band[, "upr"] * 100

# ---------------------------------------------------------------- plots ------
r_lab <- unname(pear$estimate)
p_lab <- pear$p.value
p_txt <- if (p_lab < 2.2e-16) "italic(p) < 2.2 %*% 10^-16" else sprintf("italic(p) == %.3g", p_lab)
ann   <- sprintf("italic(R) == %.3f*','~%s", r_lab, p_txt)

# --- panel A: per-locus scatter, linear fit, 95% confidence band ------------
pA <- ggplot(dat, aes(x = logTPM, y = recovery_pct)) +
  geom_ribbon(data = grid, aes(x = logTPM, ymin = lwr, ymax = upr),
              inherit.aes = FALSE, fill = COL_RIBBON, alpha = 0.9) +
  geom_point(colour = COL_POINT, alpha = 0.10, size = 0.8, stroke = 0) +
  geom_line(data = grid, aes(x = logTPM, y = fit), colour = COL_FIT,
            linewidth = FIT_LW, inherit.aes = FALSE) +
  annotate("text", x = x_rng[1] + 0.03 * diff(x_rng), y = 0.4,
           label = ann, parse = TRUE, hjust = 0, vjust = 0, size = 4.2) +
  scale_x_continuous(breaks = seq(-2, 4, 1),
                     expand = expansion(mult = c(0.02, 0.03))) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = x_lab, y = "Gene Recovery Rate (%)") +
  theme_paper()

# --- panel B: mean recovery rate per expression decile ----------------------
dec_lines <- grid %>% filter(logTPM >= min(dec_tab$logTPM_mean) - 0.15,
                             logTPM <= max(dec_tab$logTPM_mean) + 0.15)

pB <- ggplot(dec_tab, aes(x = logTPM_mean, y = recovery_mean)) +
  geom_ribbon(data = dec_lines, aes(x = logTPM, ymin = lwr, ymax = upr),
              inherit.aes = FALSE, fill = COL_RIBBON, alpha = 0.9) +
  geom_line(data = dec_lines, aes(x = logTPM, y = fit), colour = COL_FIT,
            linewidth = FIT_LW, inherit.aes = FALSE) +
  geom_errorbar(aes(ymin = recovery_mean - recovery_ci,
                    ymax = recovery_mean + recovery_ci),
                width = 0, colour = "grey20", linewidth = 0.8) +
  geom_point(size = 3.2, shape = 21, fill = COL_BAR, colour = "grey15", stroke = 0.5) +
  scale_x_continuous(breaks = seq(-1, 1, 0.5),
                     expand = expansion(mult = c(0.06, 0.06))) +
  scale_y_continuous(limits = c(15, 40), breaks = seq(15, 40, 5),
                     expand = expansion(mult = c(0.02, 0.05))) +
  labs(x = x_lab, y = "Mean Gene Recovery Rate (%)") +
  theme_paper()

fig1 <- pA + pB +
  plot_layout(widths = c(1.12, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = BASE_SIZE + 1, face = "bold"))

# --- Fig. S1: distributions of the two analysed variables -------------------
count_tab <- data.frame(recovered_species = 0:N_species_total) %>%
  left_join(dat %>% count(recovered_species), by = "recovered_species") %>%
  mutate(n = ifelse(is.na(n), 0, n))

pS1 <- ggplot(count_tab, aes(x = factor(recovered_species), y = n)) +
  geom_col(fill = COL_TEAL, width = 0.78) +
  scale_x_discrete(breaks = c(0, 2, 4, 6, 8, 10, 12, 14, 16, 18)) +
  scale_y_continuous(labels = label_comma(),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Number of Species Recovered per Locus", y = "Number of Loci") +
  theme_paper()

pS2 <- ggplot(dat, aes(x = logTPM)) +
  geom_histogram(bins = 60, fill = COL_TEAL, colour = "white", linewidth = 0.2) +
  scale_x_continuous(breaks = seq(-2, 4, 1),
                     expand = expansion(mult = c(0.01, 0.02))) +
  scale_y_continuous(labels = label_comma(),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(x = x_lab, y = "Number of Loci") +
  theme_paper()

figS <- pS1 + pS2 +
  plot_layout(widths = c(1, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = BASE_SIZE + 1, face = "bold"))

# ---------------------------------------------------------------- export -----
save_fig <- function(plot, stem, width = 6.6, height = 5.2) {
  ggsave(file.path(fig_dir, paste0(stem, ".png")), plot,
         device = agg_png, width = width, height = height, units = "in",
         dpi = 600, bg = "white")
  ggsave(file.path(fig_dir, paste0(stem, ".pdf")), plot,
         device = cairo_pdf, width = width, height = height, units = "in",
         bg = "white")
  invisible(TRUE)
}

save_fig(fig1, "Fig1_expression_vs_recovery", width = 9.6, height = 4.8)
save_fig(figS, "FigS1_expression_and_recovery_distributions", width = 9.6, height = 4.4)

# ---------------------------------------------------------------- report -----
sink(file.path(script_dir, "results_summary.txt"))
cat("Gene expression (TPM) vs. gene recovery rate\n")
cat("=============================================\n")
cat(sprintf("Input file      : %s\n", basename(input_file)))
cat(sprintf("Loci analysed   : %d\n", nrow(dat)))
cat(sprintf("Species (trials): %d\n", N_species_total))
cat(sprintf("TPM             : median %.3f, IQR %.3f-%.3f, max %.1f, zeros %d\n",
            median(dat$TPM), quantile(dat$TPM, .25), quantile(dat$TPM, .75),
            max(dat$TPM), sum(dat$TPM == 0)))
cat(sprintf("Recovery rate   : mean %.1f%%, median %.1f%%, range %.1f-%.1f%%\n",
            mean(dat$recovery_pct), median(dat$recovery_pct),
            min(dat$recovery_pct), max(dat$recovery_pct)))
cat("\nPearson correlation (log10 TPM):\n"); print(pear)
cat("\nSpearman correlation (raw TPM):\n"); print(spea)
cat("\nLinear model recovery_rate ~ log10(TPM + 0.01):\n"); print(sm)
cat("\nQuasi-binomial GLM (19 species per locus), robustness check:\n"); print(glm_tab)
cat(sprintf("\nSlope: %.2f percentage points of recovery per 10-fold TPM increase (95%% CI %.2f to %.2f)\n",
            coef(fit)[2] * 100, ci_fit[2, 1] * 100, ci_fit[2, 2] * 100))
cat("\nRecovery rate by TPM decile:\n"); print(as.data.frame(dec_tab), digits = 3)
sink()

cat(readLines(file.path(script_dir, "results_summary.txt")), sep = "\n")
cat("\nFigures:\n"); print(list.files(fig_dir, pattern = "\\.(png|pdf)$"))
cat("Tables:\n");  print(list.files(tab_dir))
