#!/usr/bin/env Rscript

# ==============================================================================
# Population structure plots and the four-panel layout
#
# Top left: pairwise FST heatmap (Fst_Heatmap_Matrix.pdf/.jpg).
# Top right: PCA scatterplot (pca12.pdf/.jpg).
# Bottom left: ADMIXTURE CV curve (Admixture_CV_Error.pdf/.jpg).
# Bottom right: fastStructure likelihood curve (fastStructure_bestLikelihood.pdf/.jpg).
#
# Combine all panels into Population_structure_panel.pdf/.jpg.
#
# Usage
# Rscript plot_population_structure_panels.R runs the configured dataset directories.
# Rscript plot_population_structure_panels.R <dir1> <dir2> processes the specified directories.
# Rscript plot_population_structure_panels.R --demo previews the layout with synthetic data.
#
# Plot settings
# Use the graphics device default font and regular weight.
# Align equal-sized panels using gtable.
# Export vector PDF and JPEG previews.
# ==============================================================================

# ==============================================================================
# 1. Configuration
# ==============================================================================

# Dataset root directories
target_dirs <- c(
  Sys.getenv("POPGEN_RESULTS_DIR", "Run_neutral_combined_Results")
  # "Run_cds_Results",
  # "Run_4D_sites_Results",
  # "Run_supercontigs_Results"
)

# Result subdirectories
subdirs <- list(
  fst   = "06_FST",
  pca   = "02_PCA",
  admix = "03_Admixture",
  fs    = "05_fastStructure"
)

# Output settings
out_formats <- c("pdf", "jpg")  # Add PNG to this vector if needed.
fig_dpi     <- 300
show_titles <- FALSE  # Show a title above each panel when TRUE.

# Four-panel layout dimensions in inches
# Use the maximum decoration widths to define a common panel size.
# Draw square panels and calculate canvas height automatically.
panel_cell_w   <- 5.55
panel_tag_cex  <- 11  # Panel label size
panel_tag_bold <- FALSE  # Use bold panel labels when TRUE.
base_text_size <- 11 

# Panel spacing in inches
panel_gap <- 0.12

# FST heatmap settings
fst_plot_values   <- TRUE  # Show FST values in the lower triangle.
fst_plot_signif   <- TRUE  # Show significance stars using the configured P-value thresholds.
fst_cluster_order <- FALSE  # Reorder populations by hierarchical clustering of FST distances when TRUE.
fst_p_cut <- c(p05 = 0.05, p01 = 0.01, p001 = 0.001)
# Use a sequential palette or a diverging palette when negative FST values occur.
fst_palette <- c("#fff7ec", "#fee8c8", "#fdd49e", "#fdbb84",
                 "#fc8d59", "#ef6548", "#d7301f", "#7f0000")

# PCA settings
pca_show_ellipse  <- TRUE  # Add 68 percent confidence ellipses.
pca_ellipse_level <- 0.68
pca_min_ellipse_n <- 4
pca_pcs           <- c(x = 1, y = 2)
pca_square        <- TRUE  # Draw a square PCA panel.

# ==============================================================================
# 2. Dependencies and common functions
# ==============================================================================

for (pkg in c("ggplot2")) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    try(install.packages(pkg, repos = "https://cloud.r-project.org"), silent = TRUE)
  }
}
if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Package 'ggplot2' is required but not installed.")
}
suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
})

# Publication theme with a fine black border and no grid lines.
theme_pub <- function(base_size = 9) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.major  = element_blank(),
      panel.grid.minor  = element_blank(),
      panel.border      = element_rect(colour = "black", fill = NA, linewidth = 0.55),
      axis.text         = element_text(colour = "black"),
      axis.title        = element_text(colour = "black"),
      axis.ticks        = element_line(colour = "black", linewidth = 0.3),
      axis.ticks.length = unit(0.08, "cm"),
      legend.background = element_blank(),
      legend.key        = element_blank(),
      legend.title      = element_text(colour = "black"),
      legend.text       = element_text(colour = "black"),
      plot.title        = element_text(hjust = 0.5),
      plot.margin       = margin(t = 8, r = 5, b = 3, l = 3)
    )
}

# Use Cairo PDF when available.
open_device <- function(fn, fmt, width, height, dpi = fig_dpi) {
  if (identical(fmt, "pdf")) {
    if (isTRUE(capabilities("cairo"))) {
      grDevices::cairo_pdf(fn, width = width, height = height, bg = "white")
    } else {
      grDevices::pdf(fn, width = width, height = height, bg = "white")
    }
  } else if (identical(fmt, "png")) {
    if (isTRUE(capabilities("cairo"))) {
      grDevices::png(fn, width = width, height = height, units = "in", res = dpi,
                     bg = "white", type = "cairo")
    } else {
      grDevices::png(fn, width = width, height = height, units = "in", res = dpi,
                     bg = "white")
    }
  } else {
    if (isTRUE(capabilities("cairo"))) {
      grDevices::jpeg(fn, width = width, height = height, units = "in", res = dpi,
                      bg = "white", quality = 100, type = "cairo")
    } else {
      grDevices::jpeg(fn, width = width, height = height, units = "in", res = dpi,
                      bg = "white", quality = 100)
    }
  }
}

# Save a single plot.
save_single <- function(p, path_base, width, height, dpi = fig_dpi) {
  for (fmt in out_formats) {
    fn <- paste0(path_base, ".", fmt)
    tryCatch({
      open_device(fn, fmt, width, height, dpi)
      print(p)
      dev.off()
    }, error = function(e) {
      if (dev.cur() > 1) dev.off()
      cat(sprintf("[WARN] cannot write %s : %s\n", fn, conditionMessage(e)))
    })
  }
  invisible(NULL)
}

# Align the decorations around all four panel borders with gtable.
align_grobs <- function(panels) {
  keys <- c("a", "b", "c", "d")
  gts <- lapply(keys, function(k) if (!is.null(panels[[k]])) ggplotGrob(panels[[k]]) else NULL)

  info <- lapply(gts, function(g) {
    if (is.null(g)) return(NULL)
    pc <- g$layout$l[grepl("^panel", g$layout$name)][1]
    pr <- g$layout$t[grepl("^panel", g$layout$name)][1]
    list(pc = pc, pr = pr,
         left   = convertWidth(sum(g$widths[seq_len(pc - 1)]), "in", TRUE),
         right  = convertWidth(sum(g$widths[seq.int(pc + 1, length(g$widths))]), "in", TRUE),
         top    = convertHeight(sum(g$heights[seq_len(pr - 1)]), "in", TRUE),
         bottom = convertHeight(sum(g$heights[seq.int(pr + 1, length(g$heights))]), "in", TRUE))
  })

  pick <- function(field) {
    max(vapply(info, function(x) if (is.null(x)) 0 else x[[field]], numeric(1)))
  }
  L  <- pick("left");  R <- pick("right")
  Tt <- pick("top");   B <- pick("bottom")

  for (i in seq_along(gts)) {
    g <- gts[[i]]
    if (is.null(g)) next
    pad <- info[[i]]
    if (L - pad$left     > 1e-6) g <- gtable::gtable_add_cols(g, unit(L - pad$left, "in"), pos = 0)
    if (R - pad$right    > 1e-6) g <- gtable::gtable_add_cols(g, unit(R - pad$right, "in"), pos = -1)
    if (Tt - pad$top     > 1e-6) g <- gtable::gtable_add_rows(g, unit(Tt - pad$top, "in"), pos = 0)
    if (B - pad$bottom   > 1e-6) g <- gtable::gtable_add_rows(g, unit(B - pad$bottom, "in"), pos = -1)
    gts[[i]] <- g
  }
  stats::setNames(gts, keys)
}

# Calculate the common square panel size and canvas dimensions.
build_panel_layout <- function(panels, cell_w) {
  tmp <- tempfile(fileext = ".pdf")
  if (isTRUE(capabilities("cairo"))) {
    grDevices::cairo_pdf(tmp, width = 6, height = 6)
  } else {
    grDevices::pdf(tmp, width = 6, height = 6)
  }
  on.exit({ grDevices::dev.off(); unlink(tmp) }, add = TRUE)

  gts <- align_grobs(panels)

  # Use the first available aligned gtable to measure decorations.
  ref <- Filter(Negate(is.null), gts)[[1]]
  pc <- ref$layout$l[grepl("^panel", ref$layout$name)][1]
  pr <- ref$layout$t[grepl("^panel", ref$layout$name)][1]
  L  <- convertWidth(sum(ref$widths[seq_len(pc - 1)]), "in", TRUE)
  R  <- convertWidth(sum(ref$widths[seq.int(pc + 1, length(ref$widths))]), "in", TRUE)
  Tt <- convertHeight(sum(ref$heights[seq_len(pr - 1)]), "in", TRUE)
  B  <- convertHeight(sum(ref$heights[seq.int(pr + 1, length(ref$heights))]), "in", TRUE)

  panel <- cell_w - L - R
  if (!is.finite(panel) || panel <= 0.5) stop("cell_w too small for the decorations")

  # Set every gtable panel row and column to the same dimension.
  for (i in seq_along(gts)) {
    g <- gts[[i]]
    if (is.null(g)) next
    pci <- g$layout$l[grepl("^panel", g$layout$name)][1]
    pri <- g$layout$t[grepl("^panel", g$layout$name)][1]
    g$widths[pci]  <- unit(panel, "in")
    g$heights[pri] <- unit(panel, "in")
    gts[[i]] <- g
  }

  list(gts = gts, panel = panel,
       total_w = L + panel + R, total_h = Tt + panel + B)
}

save_panel <- function(panels, path_base,
                       cell_w = panel_cell_w,
                       labels = c("(a)", "(b)", "(c)", "(d)"),
                       gap = panel_gap, tag_cex = panel_tag_cex,
                       pad = 0.06, dpi = fig_dpi) {
  lay <- build_panel_layout(panels, cell_w)

  fig_w <- 2 * cell_w + gap + 2 * pad
  fig_h <- 2 * lay$total_h + gap + 2 * pad

  draw <- function() {
    grid.newpage()
    pushViewport(viewport(width = unit(fig_w, "in"), height = unit(fig_h, "in")))
    pushViewport(viewport(
      width = unit(fig_w - 2 * pad, "in"), height = unit(fig_h - 2 * pad, "in"),
      layout = grid.layout(
        3, 3,
        widths  = unit.c(unit(cell_w, "in"), unit(gap, "in"), unit(cell_w, "in")),
        heights = unit.c(unit(lay$total_h, "in"), unit(gap, "in"),
                         unit(lay$total_h, "in")))))

    pos <- list(a = c(1, 1), b = c(1, 3), c = c(3, 1), d = c(3, 3))

    for (k in c("a", "b", "c", "d")) {
      g <- lay$gts[[k]]
      if (is.null(g)) next
      r <- pos[[k]][1]; cc <- pos[[k]][2]

      pushViewport(viewport(layout.pos.row = r, layout.pos.col = cc))
      pushViewport(viewport(x = 0, y = 1, just = c("left", "top"),
                            width = unit(lay$total_w, "in"),
                            height = unit(lay$total_h, "in")))
      grid.draw(g)
      popViewport()

      grid.text(labels[which(c("a", "b", "c", "d") == k)],
                x = unit(0.002, "npc"), y = unit(0.999, "npc"),
                just = c("left", "top"),
                gp = gpar(fontsize = tag_cex,
                          fontface = if (isTRUE(panel_tag_bold)) "bold" else "plain"))
      popViewport()
    }
    popViewport(2)
  }

  for (fmt in out_formats) {
    fn <- paste0(path_base, ".", fmt)
    tryCatch({
      open_device(fn, fmt, fig_w, fig_h, dpi)
      draw()
      dev.off()
    }, error = function(e) {
      if (dev.cur() > 1) dev.off()
      cat(sprintf("[WARN] cannot write %s : %s\n", fn, conditionMessage(e)))
    })
  }
  invisible(NULL)
}

# Place the best K label in the corner farthest from the observations.
pick_free_corner <- function(x, y) {
  xr <- range(x, na.rm = TRUE); yr <- range(y, na.rm = TRUE)
  dx <- if (diff(xr) > 0) diff(xr) else 1
  dy <- if (diff(yr) > 0) diff(yr) else 1
  xn <- (x - xr[1]) / dx; yn <- (y - yr[1]) / dy
  corners <- list(c(0, 0), c(1, 0), c(0, 1), c(1, 1))
  dists <- vapply(corners, function(k) min(sqrt((xn - k[1])^2 + (yn - k[2])^2)),
                  numeric(1))
  k <- corners[[which.max(dists)]]
  list(x     = xr[1] + dx * (if (k[1] == 0) 0.02 else 0.98),
       y     = yr[1] + dy * (if (k[2] == 0) 0.06 else 0.94),
       hjust = if (k[1] == 0) 0 else 1,
       vjust = if (k[2] == 0) 0 else 1)
}

# Shared curve style for ADMIXTURE and fastStructure; requires x and y columns.
plot_curve <- function(df, best, xlab, ylab, ylab_fmt) {
  cc <- pick_free_corner(df$x, df$y)
  ggplot(df, aes(x = x, y = y)) +
    geom_vline(xintercept = best, linetype = "22", colour = "grey55",
               linewidth = 0.35) +
    geom_line(colour = "grey20", linewidth = 0.55) +
    geom_point(colour = "grey20", size = 1.8) +
    geom_point(data = df[df$x == best, , drop = FALSE],
               shape = 21, fill = "#c0392b", colour = "black",
               size = 2, stroke = 0.5) +
    annotate("text", x = cc$x, y = cc$y, hjust = cc$hjust, vjust = cc$vjust,
             label = paste0("best K = ", best), size = 2.8, colour = "grey15") +
    scale_x_continuous(breaks = sort(unique(df$x)),
                       expand = expansion(mult = c(0.04, 0.04))) +
    scale_y_continuous(labels = ylab_fmt,
                       expand = expansion(mult = c(0.10, 0.12))) +
    labs(x = xlab, y = ylab) +
    theme_pub(base_size = base_text_size)
}

# ==============================================================================
# 3. Plot builders returning ggplot objects
# ==============================================================================

# --------------------------
# FST heatmap with values and significance stars in the lower triangle.
# --------------------------
build_fst_heatmap <- function(base_dir, sub_dir) {
  work_dir  <- file.path(base_dir, sub_dir)
  fst_file  <- file.path(work_dir, "Global_Pairwise_Fst_Matrix.csv")
  pval_file <- file.path(work_dir, "Global_Pairwise_Pvalue_Matrix.csv")

  if (!file.exists(fst_file)) {
    cat(sprintf("[SKIP] FST matrix not found in: %s\n", work_dir))
    return(NULL)
  }

  cat(sprintf("[PLOT] FST heatmap: %s\n", work_dir))

  tryCatch({
    fst_mat <- read.csv(fst_file, row.names = 1, check.names = FALSE)
    fst_mat[] <- lapply(fst_mat, function(x) suppressWarnings(as.numeric(x)))
    fst_mat <- as.matrix(fst_mat)

    pval_mat <- NULL
    if (file.exists(pval_file)) {
      tmp <- read.csv(pval_file, row.names = 1, check.names = FALSE)
      tmp[] <- lapply(tmp, function(x) suppressWarnings(as.numeric(x)))
      tmp <- as.matrix(tmp)
      if (all(rownames(fst_mat) %in% rownames(tmp)) &&
          all(colnames(fst_mat) %in% colnames(tmp))) {
        pval_mat <- tmp[rownames(fst_mat), colnames(fst_mat), drop = FALSE]
      } else {
        cat("[WARN] P-value matrix does not match FST matrix; plotting without stars\n")
      }
    } else {
      cat("[WARN] P-value matrix not found; plotting without stars\n")
    }

    n_pop <- nrow(fst_mat)
    if (n_pop < 2) stop("fewer than two populations")
    pops <- colnames(fst_mat)

    # Fill missing values from the opposite triangle.
    off <- !diag(TRUE, n_pop)
    if (any(is.na(fst_mat[off]))) {
      mirror <- t(fst_mat)
      fst_mat[off & is.na(fst_mat)] <- mirror[off & is.na(fst_mat)]
    }
    if (!is.null(pval_mat) && any(is.na(pval_mat[off]))) {
      mirror <- t(pval_mat)
      pval_mat[off & is.na(pval_mat)] <- mirror[off & is.na(pval_mat)]
    }

    if (isTRUE(fst_cluster_order) && n_pop >= 3) {
      m <- fst_mat; diag(m) <- 0
      if (!any(is.na(m))) {
        hc   <- hclust(as.dist(m), method = "average")
        pops <- pops[hc$order]
        fst_mat <- fst_mat[pops, pops, drop = FALSE]
        if (!is.null(pval_mat)) pval_mat <- pval_mat[pops, pops, drop = FALSE]
      } else {
        cat("[WARN] NA in FST matrix, keep original population order\n")
      }
    }

    df <- data.frame(Pop1 = rep(pops, times = n_pop),
                     Pop2 = rep(pops, each  = n_pop),
                     stringsAsFactors = FALSE)
    df$Fst  <- as.vector(fst_mat[pops, pops])
    df$Pval <- if (is.null(pval_mat)) NA_real_ else as.vector(pval_mat[pops, pops])

    df$is_diag <- df$Pop1 == df$Pop2
    df$Fst[df$is_diag]  <- NA_real_
    df$Pval[df$is_diag] <- NA_real_

    is_lower <- match(df$Pop1, pops) > match(df$Pop2, pops)

    df$Pop2 <- factor(df$Pop2, levels = pops)
    df$Pop1 <- factor(df$Pop1, levels = rev(pops))

    max_fst <- max(df$Fst, na.rm = TRUE)
    min_fst <- min(df$Fst, na.rm = TRUE)
    digits  <- if (n_pop <= 16) 3 else 2

    val_txt  <- ifelse(is.na(df$Fst), "",
                       formatC(df$Fst, format = "f", digits = digits))
    star_txt <- ifelse(is.na(df$Pval), "",
                ifelse(df$Pval < fst_p_cut[["p001"]], "***",
                ifelse(df$Pval < fst_p_cut[["p01"]],  "**",
                ifelse(df$Pval < fst_p_cut[["p05"]],  "*", ""))))

    df$val_lab  <- ""
    df$star_lab <- ""
    if (isTRUE(fst_plot_values)) df$val_lab[is_lower] <- val_txt[is_lower]
    if (isTRUE(fst_plot_signif)) df$star_lab[is_lower] <- star_txt[is_lower]
    df$val_lab[df$is_diag] <- "-"

    # Use light text on dark tiles and dark text on light tiles.
    thr  <- min_fst + 0.55 * (max_fst - min_fst)
    df$txt_col <- ifelse(!is.na(df$Fst) & df$Fst >= thr, "white", "grey15")
    df$txt_col[df$is_diag] <- "grey15"

    # Scale text size and line width to the number of populations.
    val_size  <- if (n_pop <= 8) 3 else if (n_pop <= 12) 2.1 else
                 if (n_pop <= 16) 1.8 else 1.5
    star_size <- val_size * 0.80
    ax_size   <- if (n_pop <= 10) 7.5 else if (n_pop <= 20) 6.8 else 6.0
    tile_lw   <- if (n_pop <= 20) 0.35 else 0.12
    v_shift   <- 0.13  # Move the value upward relative to the tile center.
    s_shift   <- 0.27  # Move significance stars downward relative to the tile center.

    # Color palettes
    lim_max <- if (max_fst > 0) max_fst else 1
    cbar <- guide_colourbar(barheight = unit(1.15, "cm"),
                            barwidth  = unit(0.26, "cm"),
                            title.vjust = 0.9)
    if (min_fst < 0) {
      lim <- max(abs(c(min_fst, max_fst)))
      fill_scale <- scale_fill_gradient2(
        low = "#2166ac", mid = "#f7f7f7", high = "#b2182b", midpoint = 0,
        limits = c(-lim, lim), na.value = "grey92",
        name = expression(italic(F)[ST]), guide = cbar)
    } else {
      fill_scale <- scale_fill_gradientn(
        colours = fst_palette, limits = c(0, lim_max), na.value = "grey92",
        name = expression(italic(F)[ST]), guide = cbar)
    }

    p <- ggplot(df, aes(x = Pop2, y = Pop1, fill = Fst)) +
      geom_tile(colour = "white", linewidth = tile_lw) +
      geom_text(aes(label = val_lab, colour = txt_col),
                size = val_size, nudge_y = v_shift, show.legend = FALSE) +
      geom_text(aes(label = star_lab, colour = txt_col),
                size = star_size, nudge_y = -s_shift, show.legend = FALSE) +
      scale_colour_identity() +
      fill_scale +
      scale_x_discrete(expand = c(0, 0)) +
      scale_y_discrete(expand = c(0, 0)) +
      labs(title = if (isTRUE(show_titles)) "Pairwise genetic differentiation" else NULL) +
      theme_pub(base_size = ax_size + 1) +
      theme(
        axis.title  = element_blank(),
        axis.ticks  = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = ax_size),
        axis.text.y = element_text(size = ax_size)
      )

    cat(sprintf("       -> %d populations (%.3f to %.3f)\n",
                n_pop, min_fst, max_fst))
    p

  }, error = function(e) {
    cat(sprintf("[ERROR] FST heatmap in %s: %s\n", work_dir, conditionMessage(e)))
    NULL
  })
}

# --------------------------
# Square PCA scatterplot with automatic legend placement.
# Use the configured population colors and symbols.
# --------------------------
build_pca <- function(base_dir, sub_dir, pc_x = pca_pcs[["x"]], pc_y = pca_pcs[["y"]]) {
  work_dir  <- file.path(base_dir, sub_dir)
  vec_files <- list.files(work_dir, pattern = "\\.eigenvec$", full.names = TRUE)

  if (length(vec_files) == 0) {
    cat(sprintf("[SKIP] PCA eigenvec not found in: %s\n", work_dir))
    return(NULL)
  }

  cat(sprintf("[PLOT] PCA: %s\n", work_dir))

  tryCatch({
    pref     <- grep("QC1_pruned", vec_files, value = TRUE)
    vec_file <- if (length(pref) > 0) pref[1] else vec_files[1]

    val_file <- sub("\\.eigenvec$", ".eigenval", vec_file)
    if (!file.exists(val_file)) {
      cand     <- list.files(work_dir, pattern = "\\.eigenval$", full.names = TRUE)
      val_file <- if (length(cand) > 0) cand[1] else NA_character_
    }

    a <- read.table(vec_file, header = FALSE, stringsAsFactors = FALSE)
    if (ncol(a) < 3) stop("eigenvec has fewer than 3 columns")
    colnames(a)[1:2] <- c("FID", "IID")
    n_pc <- ncol(a) - 2
    colnames(a)[3:ncol(a)] <- paste0("PC", seq_len(n_pc))
    if (pc_x > n_pc || pc_y > n_pc) stop("requested PC does not exist in eigenvec")

    # Search the dataset directory and its two parents for the best matching pop.map.
    cand_dirs <- unique(c(base_dir, dirname(base_dir), dirname(dirname(base_dir))))
    map_files <- unlist(lapply(cand_dirs, function(p)
      list.files(p, pattern = "^pop\\.map$", full.names = TRUE)), use.names = FALSE)
    map_files <- unique(map_files[file.exists(map_files)])

    pop_info <- NULL
    best_hit <- -1
    if (length(map_files) > 0) {
      for (mf in map_files) {
        tmp <- tryCatch(read.table(mf, header = FALSE, stringsAsFactors = FALSE),
                        error = function(e) NULL)
        if (is.null(tmp) || nrow(tmp) == 0 || ncol(tmp) < 2) next
        if (tmp$V1[1] %in% c("FID", "IID", "#FID", "Sample", "sample", "Individual")) {
          tmp <- tmp[-1, , drop = FALSE]
        }
        hit <- sum(a$IID %in% tmp$V1)
        if (hit > best_hit) { best_hit <- hit; pop_info <- tmp }
      }
    }

    if (!is.null(pop_info) && best_hit > 0) {
      a$Group <- pop_info$V2[match(a$IID, pop_info$V1)]
      n_na    <- sum(is.na(a$Group))
      if (n_na > 0) {
        cat(sprintf("[WARN] %d samples not found in pop.map, parsed from IID\n", n_na))
        a$Group[is.na(a$Group)] <- sapply(
          strsplit(a$IID[is.na(a$Group)], "_"),
          function(x) if (length(x) >= 2) x[2] else x[1])
      }
    } else {
      cat("[WARN] pop.map not found (or no sample matched); population parsed from IID\n")
      a$Group <- sapply(strsplit(a$IID, "_"),
                        function(x) if (length(x) >= 2) x[2] else x[1])
    }
    a$Group[is.na(a$Group) | a$Group == ""] <- "Unassigned"

    pc_pct <- c(NA_real_, NA_real_)
    if (!is.na(val_file) && file.exists(val_file)) {
      ev     <- read.table(val_file, header = FALSE)[, 1]
      pc_pct <- round(100 * ev[c(pc_x, pc_y)] / sum(ev), 2)
    }
    lab_x <- if (is.na(pc_pct[1])) sprintf("PC%d", pc_x) else
             sprintf("PC%d (%.2f%%)", pc_x, pc_pct[1])
    lab_y <- if (is.na(pc_pct[2])) sprintf("PC%d", pc_y) else
             sprintf("PC%d (%.2f%%)", pc_y, pc_pct[2])

    # Population colors and symbols
    color_palette <- c("blue", "cyan", "darkgreen", "orange", "purple",
                       "brown", "red", "pink", "darkblue", "gray50")
    shape_palette <- c(16, 17, 15, 18, 1, 2, 0, 5, 6, 13)

    unique_groups <- sort(unique(a$Group))
    n_groups      <- length(unique_groups)

    if (n_groups > length(color_palette)) {
      warning(sprintf("The number of populations (%d) exceeds the palette size; colors and symbols will be recycled.", n_groups))
      color_palette <- rep(color_palette, length.out = n_groups)
      shape_palette <- rep(shape_palette, length.out = n_groups)
    }
    group_colors_map <- setNames(color_palette[seq_len(n_groups)], unique_groups)
    group_shapes_map <- setNames(shape_palette[seq_len(n_groups)], unique_groups)

    a$pcx <- a[[paste0("PC", pc_x)]]
    a$pcy <- a[[paste0("PC", pc_y)]]

    p <- ggplot(a, aes(x = pcx, y = pcy, colour = Group, shape = Group))

    if (isTRUE(pca_show_ellipse)) {
      tab <- table(a$Group)
      ok  <- names(tab)[tab >= pca_min_ellipse_n]
      if (length(ok) > 0) {
        p <- tryCatch(
          p + stat_ellipse(
            data = a[a$Group %in% ok, , drop = FALSE],
            aes(x = pcx, y = pcy, colour = Group),
            type = "norm", level = pca_ellipse_level,
            linewidth = 0.3, alpha = 0.7,
            show.legend = FALSE, inherit.aes = FALSE),
          error = function(e) {
            cat(sprintf("[WARN] confidence ellipse skipped: %s\n", conditionMessage(e)))
            p
          })
      }
    }

    # Place the legend in the corner with the fewest samples.
    xmid <- mean(range(a$pcx)); ymid <- mean(range(a$pcy))
    cnt <- c(
      topleft     = sum(a$pcx <= xmid & a$pcy >  ymid),
      topright    = sum(a$pcx >  xmid & a$pcy >  ymid),
      bottomleft  = sum(a$pcx <= xmid & a$pcy <= ymid),
      bottomright = sum(a$pcx >  xmid & a$pcy <= ymid)
    )
    corner <- names(cnt)[which.min(cnt)]
    leg_pos <- switch(corner,
      topleft     = c(0.015, 0.985),
      topright    = c(0.985, 0.985),
      bottomleft  = c(0.015, 0.015),
      bottomright = c(0.985, 0.015))
    leg_just <- switch(corner,
      topleft = c(0, 1), topright = c(1, 1),
      bottomleft = c(0, 0), bottomright = c(1, 0))

    p <- p +
      geom_hline(yintercept = 0, linetype = "22", colour = "grey70", linewidth = 0.25) +
      geom_vline(xintercept = 0, linetype = "22", colour = "grey70", linewidth = 0.25) +
      geom_point(size = 2, stroke = 0.5) +
      scale_colour_manual(values = group_colors_map, name = "Population") +
      scale_shape_manual(values = group_shapes_map, name = "Population") +
      scale_x_continuous(expand = expansion(mult = 0.06)) +
      scale_y_continuous(expand = expansion(mult = 0.08)) +
      labs(x = lab_x, y = lab_y,
           title = if (isTRUE(show_titles)) "Principal component analysis" else NULL) +
      theme_pub(base_size = base_text_size) +
      theme(
        # legend.position       = leg_pos,
        # legend.justification  = leg_just,
        # legend.background     = element_rect(fill = adjustcolor("white", 0.85),
                                             # colour = NA),
        # legend.box.background = element_rect(fill = adjustcolor("white", 0.85),
                                             # colour = NA),
        legend.position = "right",  # Or set the legend position to bottom.
		legend.key.height     = unit(0.42, "cm"),  # Legend key height
        legend.key.width      = unit(0.42, "cm"),  # Legend key width
        legend.key.size       = unit(0.2, "cm"),
        legend.spacing.y      = unit(0.01, "cm"),  # Vertical spacing between entries
		legend.spacing.x      = unit(0.15, "cm"),  # Horizontal spacing between symbol and text
        legend.title          = element_text(size = 6.5),
        legend.text           = element_text(size = 6)
      ) +
      guides(colour = guide_legend(
        ncol = if (n_groups > 10) 2 else 1,
        override.aes = list(size = 2.2, stroke = 0.5)))

    if (isTRUE(pca_square)) p <- p + theme(aspect.ratio = NULL)

    cat(sprintf("       -> %d samples, %d populations (%s vs %s), legend at %s\n",
                nrow(a), n_groups, lab_x, lab_y, corner))
    p

  }, error = function(e) {
    cat(sprintf("[ERROR] PCA in %s: %s\n", work_dir, conditionMessage(e)))
    NULL
  })
}

# --------------------------
# ADMIXTURE cross-validation error by K.
# --------------------------
build_admixture <- function(base_dir, sub_dir) {
  work_dir  <- file.path(base_dir, sub_dir)
  file_path <- file.path(work_dir, "cv_error_summary.txt")

  if (!file.exists(file_path)) {
    cat(sprintf("[SKIP] ADMIXTURE CV file not found in: %s\n", work_dir))
    return(NULL)
  }

  cat(sprintf("[PLOT] ADMIXTURE: %s\n", work_dir))

  tryCatch({
    raw <- trimws(readLines(file_path, warn = FALSE))
    raw <- raw[nzchar(raw)]

    parsed <- lapply(raw, function(ln) {
      num <- regmatches(ln, gregexpr("[-+]?[0-9]*\\.?[0-9]+([eE][-+]?[0-9]+)?", ln))[[1]]
      if (length(num) < 2) return(NULL)
      data.frame(K = suppressWarnings(as.numeric(num[1])),
                 CV_error = suppressWarnings(as.numeric(num[2])),
                 stringsAsFactors = FALSE)
    })
    df <- do.call(rbind, parsed)

    if (is.null(df) || nrow(df) == 0) {
      cat("[WARN] cannot parse K / CV error from file\n")
      return(NULL)
    }
    df <- df[stats::complete.cases(df), , drop = FALSE]
    if (any(duplicated(df$K))) df <- aggregate(CV_error ~ K, data = df, FUN = mean)
    df <- df[order(df$K), , drop = FALSE]

    best_k  <- df$K[which.min(df$CV_error)]
    best_cv <- min(df$CV_error)

    p <- plot_curve(data.frame(x = df$K, y = df$CV_error), best_k,
                    xlab = expression(italic(K) ~ "(number of clusters)"),
                    ylab = "CV Error",
                    ylab_fmt = function(v) sprintf("%.3f", v))

    cat(sprintf("       -> best K = %d (CV error = %.4f)\n", best_k, best_cv))
    p

  }, error = function(e) {
    cat(sprintf("[ERROR] ADMIXTURE in %s: %s\n", work_dir, conditionMessage(e)))
    NULL
  })
}

# --------------------------
# fastStructure marginal likelihood by K.
# --------------------------
build_faststructure <- function(base_dir, sub_dir) {
  work_dir  <- file.path(base_dir, sub_dir)
  log_files <- list.files(work_dir, pattern = "\\.log$", full.names = TRUE)
  log_files <- log_files[grepl("\\.[0-9]+\\.log$", basename(log_files))]

  if (length(log_files) == 0) {
    cat(sprintf("[SKIP] fastStructure logs not found in: %s\n", work_dir))
    return(NULL)
  }

  cat(sprintf("[PLOT] fastStructure: %s\n", work_dir))

  tryCatch({
    res <- do.call(rbind, lapply(log_files, function(f) {
      k <- suppressWarnings(as.integer(sub("^.*\\.([0-9]+)\\.log$", "\\1", basename(f))))
      if (is.na(k)) return(NULL)

      lines_ <- tryCatch(readLines(f, warn = FALSE, encoding = "UTF-8"),
                         error = function(e) readLines(f, warn = FALSE))
      hit <- grep("Marginal Likelihood\\s*[=:]", lines_, value = TRUE)
      if (length(hit) == 0) return(NULL)

      val <- suppressWarnings(as.numeric(
        sub("^.*Marginal Likelihood\\s*[=:]\\s*([-+]?[0-9]*\\.?[0-9]+([eE][-+]?[0-9]+)?).*$",
            "\\1", hit[1])))
      if (is.na(val)) return(NULL)

      data.frame(K = k, Likelihood = val, stringsAsFactors = FALSE)
    }))

    if (is.null(res) || nrow(res) == 0) {
      cat("[WARN] no 'Marginal Likelihood' value parsed from logs\n")
      return(NULL)
    }
    if (any(duplicated(res$K))) res <- aggregate(Likelihood ~ K, data = res, FUN = mean)
    res <- res[order(res$K), , drop = FALSE]

    best_k  <- res$K[which.max(res$Likelihood)]
    best_ll <- max(res$Likelihood)

    p <- plot_curve(data.frame(x = res$K, y = res$Likelihood), best_k,
                    xlab = expression(italic(K) ~ "(number of clusters)"),
                    ylab = "Marginal likelihood",
                    ylab_fmt = function(v) sprintf("%.3f", v))

    cat(sprintf("       -> best K = %d (log marginal likelihood = %.4f)\n",
                best_k, best_ll))
    p

  }, error = function(e) {
    cat(sprintf("[ERROR] fastStructure in %s: %s\n", work_dir, conditionMessage(e)))
    NULL
  })
}

# ==============================================================================
# 4. Build and save plots
# ==============================================================================

run_one <- function(d) {
  if (!dir.exists(d)) {
    cat(sprintf("[SKIP] directory does not exist: %s\n", d))
    return(invisible(NULL))
  }
  cat(sprintf("\n>>> Dataset: %s\n", d))

  pa <- build_fst_heatmap(d, subdirs$fst)
  pb <- build_pca(d, subdirs$pca)
  pc <- build_admixture(d, subdirs$admix)
  pd <- build_faststructure(d, subdirs$fs)

  # Save individual plots with a square PCA panel.
  if (!is.null(pa)) save_single(pa, file.path(d, subdirs$fst, "Fst_Heatmap_Matrix"), 4.2, 4.0)
  if (!is.null(pb)) {
    pb_single <- if (isTRUE(pca_square)) pb + theme(aspect.ratio = 1) else pb
    save_single(pb_single, file.path(d, subdirs$pca, "pca12"), 4.4, 4.4)
  }
  if (!is.null(pc)) save_single(pc, file.path(d, subdirs$admix, "Admixture_CV_Error"), 3.4, 3.0)
  if (!is.null(pd)) save_single(pd, file.path(d, subdirs$fs, "fastStructure_bestLikelihood"), 3.4, 3.0)

  # Save the four-panel figure.
  if (any(!vapply(list(pa, pb, pc, pd), is.null, logical(1)))) {
    save_panel(list(a = pa, b = pb, c = pc, d = pd),
               file.path(d, "Population_structure_panel"))
    cat("       -> panel: Population_structure_panel.pdf / .jpg\n")
  }
  invisible(NULL)
}

# Generate synthetic data to verify the plot layout.
make_demo_data <- function(root = file.path(tempdir(), "plot_all_demo")) {
  unlink(root, recursive = TRUE)
  base <- file.path(root, "Run_demo")
  for (d in unlist(subdirs, use.names = FALSE)) {
    dir.create(file.path(base, d), recursive = TRUE, showWarnings = FALSE)
  }

  set.seed(20261105)
  pops   <- c("HN", "GX", "YN", "SC", "AH", "JL")
  n_each <- 12
  grp    <- rep(pops, each = n_each)
  ids    <- sprintf("S%03d_%s", seq_along(grp), grp)

  write.table(data.frame(ids, grp), file.path(root, "pop.map"),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

  pcs <- matrix(rnorm(length(ids) * 6), ncol = 6)
  g   <- as.numeric(factor(grp))
  ang <- (g - 1) * pi / 3
  pcs[, 1] <- pcs[, 1] * 0.55 + cos(ang) * 0.45 + (g - 3.5) * 0.30
  pcs[, 2] <- pcs[, 2] * 0.55 + sin(ang) * 0.45
  write.table(data.frame(ids, ids, round(pcs, 5)),
              file.path(base, subdirs$pca, "QC1_pruned_output.eigenvec"),
              quote = FALSE, row.names = FALSE, col.names = FALSE)
  write.table(data.frame(sprintf("%.4f", c(150, 70, 35, 18, 9, 4))),
              file.path(base, subdirs$pca, "QC1_pruned_output.eigenval"),
              quote = FALSE, row.names = FALSE, col.names = FALSE)

  n   <- length(pops)
  fst <- matrix(0, n, n, dimnames = list(pops, pops))
  pv  <- matrix(1, n, n, dimnames = list(pops, pops))
  for (i in seq_len(n)) for (j in seq_len(n)) {
    if (i == j) { fst[i, j] <- NA; pv[i, j] <- NA; next }
    v <- round(runif(1, 0.01, 0.28), 4)
    fst[i, j] <- v; fst[j, i] <- v
    pv[i, j] <- pv[j, i] <- round(10^(-runif(1, 0.2, 4.0)), 6)
  }
  write.csv(fst, file.path(base, subdirs$fst, "Global_Pairwise_Fst_Matrix.csv"))
  write.csv(pv,  file.path(base, subdirs$fst, "Global_Pairwise_Pvalue_Matrix.csv"))

  for (k in 2:8) {
    ll <- -(0.30 + abs(k - 4) * 0.045 + runif(1, 0, 0.01))
    writeLines(c("--------------------------------------------------",
                 sprintf("Marginal Likelihood = %.6f", ll),
                 "--------------------------------------------------"),
               file.path(base, subdirs$fs, sprintf("QC1_pruned_output.%d.log", k)))
  }

  cv <- 0.52 - c(0, 0.03, 0.06, 0.09, 0.11, 0.115, 0.11) + runif(7, -0.004, 0.004)
  writeLines(sprintf("K=%d\tCV_Error=%.6f", 2:8, cv),
             file.path(base, subdirs$admix, "cv_error_summary.txt"))

  base
}

# ==============================================================================
# 5. Entry point
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)

if ("--demo" %in% args) {
  cat("========================================================\n")
  cat("DEMO MODE: synthetic data, real data untouched\n")
  cat("========================================================\n")
  demo_base <- make_demo_data()
  run_one(demo_base)
  cat(sprintf("\nDemo figures written to:\n  %s\n", demo_base))
} else {
  dirs <- args[!grepl("^--", args)]
  if (length(dirs) == 0) dirs <- target_dirs

  cat("========================================================\n")
  cat("Batch plotting: (a) FST  (b) PCA  (c) ADMIXTURE  (d) fastStructure\n")
  cat("========================================================\n")
  for (d in dirs) run_one(d)
  cat("\n========================================================\n")
  cat("All plots finished.\n")
  cat("========================================================\n")
}
