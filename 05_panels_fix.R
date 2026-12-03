#!/usr/bin/env Rscript
# 05_panels_fix.R --- revised standalone panels (fix round), R port of 05_panels_fix.py
#   A  QC violins nFeature_RNA / percent.mt / nCount_RNA (no upper cap, raw QC)
#   B  tSNE split Normal | Tumor + donut
#   C  four-gene violins, yellow filled
#   D  CCC number / strength bars
#   E  differential number / strength heatmaps; row labels do not overlap strip
# Only standalone panels are saved; no composite multipanel figure.
#
# usage: Rscript 05_panels_fix.R INTEGRATED <rds_dir> <fig_dir>

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(cowplot)
  library(scales)
  library(grid)
})

args     <- commandArgs(trailingOnly = TRUE)
run      <- ifelse(length(args) >= 1, args[1], "INTEGRATED")
rds_dir  <- ifelse(length(args) >= 2, args[2], ".")
fig_dir  <- ifelse(length(args) >= 3, args[3], file.path("figures", "r_version", "6markers_fix"))
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
res_dir  <- file.path(dirname(dirname(dirname(fig_dir))), "results")

COLORS <- c(
  "B cells" = "#E64B35", "T cells" = "#4DBBD5", "Epithelial cells" = "#F39B7F",
  "Fibroblasts" = "#8491B4", "Myeloid cells" = "#3C5488", "Endothelial cells" = "#00A087",
  "Plasma cells" = "#DC0000", "Mast cells" = "#7E6148", "DC" = "#91D1C2", "pDC" = "#B09C85",
  "NK cells" = "#FDBF6F", "Proliferating cells" = "#A20056",
  "SMC/pericyte" = "#7F7F7F", "Neutrophils" = "#999999",
  "Neuroendocrine cells" = "#B2DF8A", "Erythrocytes" = "#67001F", "Nerve/Schwann" = "#B2DF8A",
  "Unassigned" = "#D9D9D9", "Doublets" = "#D9D9D9", "Low-quality" = "#D9D9D9"
)
DROP <- c("Doublets", "Unassigned", "Low-quality")
COND_COLORS <- c(Normal = "#E8544C", Tumor = "#2AB0C4")
GENES   <- c("LAMB1", "LAMB3", "LAMC2", "CDC25B")
YELLOW  <- "#FFD93D"
TISSUES <- c("Normal", "Tumor")

short_of <- function(x) {
  map <- c("B cells" = "B", "T cells" = "T", "Myeloid cells" = "Myeloid",
           "Fibroblasts" = "Fibro", "Plasma cells" = "Plasma",
           "Epithelial cells" = "Epi", "Endothelial cells" = "Endo")
  out <- unname(map[x]); out[is.na(out)] <- x[is.na(out)]; out
}

THEME <- theme_classic(base_size = 8.5) +
  theme(
    axis.line = element_line(linewidth = 0.32, colour = "black"),
    axis.ticks = element_line(linewidth = 0.32),
    axis.ticks.length = unit(2.5, "pt"),
    plot.title = element_text(size = 9.5, face = "bold", hjust = 0.5),
    axis.title.x = element_text(size = 9),
    axis.title.y = element_text(size = 9),
    axis.text = element_text(colour = "black"),
    panel.grid.major.y = element_line(linetype = "dotted", linewidth = 0.18, colour = "#cccccc"),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    plot.tag = element_text(size = 18, face = "bold")
  )

rds_file <- file.path(rds_dir, paste0(run, "_plotdata.rds"))
if (!file.exists(rds_file)) stop("missing data file: ", rds_file)
dat <- readRDS(rds_file)

qc    <- dat$panelA_qc
tsne  <- dat$panelB_tsne
genes <- dat$panelC_genes
cnt   <- dat$panelE_counts_by_pair
strg  <- dat$panelE_strength_by_pair

if (!is.null(dat$panelE_counts_matrix_normal)) {
  SIX <- rownames(dat$panelE_counts_matrix_normal)
} else if (!is.null(cnt)) {
  SIX <- sort(unique(cnt$source))
}
CT_SHORT <- short_of(SIX)

ct_stars <- function(p) {
  ifelse(is.na(p), "ns",
         if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns")
}

pt_csv <- file.path(res_dir, paste0("patient_gene_mean_", run, ".csv"))
pt <- if (file.exists(pt_csv)) read.csv(pt_csv, stringsAsFactors = FALSE) else NULL

qc    <- qc[qc$tissue %in% TISSUES, ]
tsne  <- tsne[tsne$tissue %in% TISSUES, ]
genes <- genes[genes$tissue %in% TISSUES, ]
qc$tissue <- factor(qc$tissue, levels = TISSUES)

cat(sprintf("[%s] cells plotted: %d (Normal %d / Tumor %d)\n", run, nrow(qc),
            sum(qc$tissue == "Normal"), sum(qc$tissue == "Tumor")))

###############################################################################
# Panel A --- QC violins, no upper cap (autoscale to full observed range)
###############################################################################
panel_A_axis <- function(metric, label) {
  df <- data.frame(tissue = qc$tissue, value = qc[[metric]])
  ggplot(df, aes(x = tissue, y = value)) +
    geom_jitter(width = 0.24, height = 0, size = 0.12, colour = "black",
                alpha = 0.85, stroke = 0, show.legend = FALSE) +
    geom_violin(fill = NA, colour = "#4d4d4d", linewidth = 0.28, width = 0.66,
                scale = "width", trim = TRUE) +
    scale_x_discrete(drop = FALSE) +
    labs(x = "Identity", y = label, title = label) +
    THEME +
    theme(axis.text.x = element_text(size = 7.5, angle = 45, hjust = 1, vjust = 1),
          axis.text.y = element_text(size = 7.5))
}

panel_A <- function() {
  panel_A_axis("nFeature_RNA", "nFeature_RNA") |
    panel_A_axis("percent.mt",   "percent.mt") |
    panel_A_axis("nCount_RNA",   "nCount_RNA")
}

grab_plot <- function(p, w, h) grid.grabExpr(print(p), width = w, height = h)

###############################################################################
# Panel B --- tSNE split by tissue + donut
###############################################################################
tsne_types <- function(df) setdiff(intersect(names(COLORS), unique(df$celltype)), DROP)

donut <- function(df) {
  types <- tsne_types(df)
  tab <- as.data.frame(table(celltype = factor(df$celltype, levels = types)))
  tab <- tab[tab$Freq > 0, ]
  ggplot(tab, aes(x = 1.75, y = Freq, fill = celltype)) +
    geom_col(width = 1, colour = "white", linewidth = 0.2) +
    coord_polar(theta = "y") +
    xlim(0, 2.5) +
    scale_fill_manual(values = COLORS, guide = "none") +
    theme_void()
}

tsne_panel <- function(df, cond, show_y = FALSE) {
  types <- tsne_types(df)
  df <- df[df$celltype %in% types, ]
  df$celltype <- factor(df$celltype, levels = types)
  g <- ggplot(df, aes(x = tSNE_1, y = tSNE_2, colour = celltype)) +
    geom_point(size = 0.12, stroke = 0, alpha = 0.9) +
    scale_colour_manual(values = COLORS, guide = "none") +
    coord_fixed(ratio = 1) +
    labs(title = cond) +
    THEME +
    theme(plot.title = element_text(size = 10, face = "bold"),
          axis.text = element_text(size = 7.5),
          panel.grid.major.y = element_blank())
  if (!show_y) {
    g <- g + theme(axis.text.y = element_blank(), axis.title.y = element_blank(),
                   axis.line.y = element_blank(), axis.ticks.y = element_blank())
  }
  lab <- do.call(rbind, lapply(types, function(t) {
    d <- df[df$celltype == t, ]
    if (nrow(d) < 10) return(NULL)
    data.frame(celltype = t, x = median(d$tSNE_1, na.rm = TRUE),
               y = median(d$tSNE_2, na.rm = TRUE))
  }))
  dx <- diff(range(df$tSNE_1)) * 0.0055
  dy <- diff(range(df$tSNE_2)) * 0.0055
  halo <- do.call(rbind, lapply(list(c(1, 0), c(-1, 0), c(0, 1), c(0, -1),
                                    c(0.7, 0.7), c(-0.7, 0.7), c(0.7, -0.7), c(-0.7, -0.7)),
                                function(o) {
                                  d <- lab
                                  d$x <- d$x + o[1] * dx
                                  d$y <- d$y + o[2] * dy
                                  d
                                }))
  g + geom_text(data = halo, aes(x = x, y = y, label = celltype),
                inherit.aes = FALSE, size = 2.6, colour = "white", fontface = "bold") +
    geom_text(data = lab, aes(x = x, y = y, label = celltype),
              inherit.aes = FALSE, size = 2.6, colour = "black")
}

panel_B <- function(W = 11.5, H = 5.8) {
  df_n <- tsne[tsne$tissue == "Normal", ]
  df_t <- tsne[tsne$tissue == "Tumor", ]
  pn <- tsne_panel(df_n, "Normal", show_y = TRUE) + labs(x = "tSNE_1", y = "tSNE_2")
  pt <- tsne_panel(df_t, "Tumor")
  dn <- donut(df_n); dt <- donut(df_t)
  dh <- 1.02; th <- H - dh; cw <- W / 2
  g <- ggdraw()
  g <- g + draw_grob(grab_plot(dn, cw, dh), x = 0, y = 1 - dh / H, width = 0.5, height = dh / H)
  g <- g + draw_grob(grab_plot(dt, cw, dh), x = 0.5, y = 1 - dh / H, width = 0.5, height = dh / H)
  g <- g + draw_grob(grab_plot(pn, cw, th), x = 0, y = 0, width = 0.5, height = th / H)
  g <- g + draw_grob(grab_plot(pt, cw, th), x = 0.5, y = 0, width = 0.5, height = th / H)
  g
}

###############################################################################
# Panel C --- four genes, yellow violins
###############################################################################
panel_C_axis <- function(gene, test = "mwu") {
  rows <- list(); k <- 0
  for (ct in SIX) {
    for (tis in TISSUES) {
      k <- k + 1
      v <- genes[[gene]][genes$celltype == ct & genes$tissue == tis]
      rows[[k]] <- data.frame(x = k - 1, y = v, tissue = tis)
    }
  }
  df <- do.call(rbind, rows)
  df <- df[is.finite(df$y), ]
  pos <- seq(0, length(rows) - 1)
  xr <- c(-0.8, length(pos) - 0.2)
  ymax <- max(df$y, na.rm = TRUE); if (!is.finite(ymax) || ymax <= 0) ymax <- 1
  yb <- ymax * 1.08

  pdat <- data.frame(x = numeric(0), y = numeric(0), lab = character(0))
  seg  <- data.frame(x0 = numeric(0), x1 = numeric(0), y = numeric(0))
  for (i in seq_along(SIX)) {
    vN <- rows[[2 * i - 1]]$y; vT <- rows[[2 * i]]$y
    if (length(vN) >= 3 && length(vT) >= 3) {
      p <- if (test == "welch")
        t.test(vN, vT, var.equal = FALSE)$p.value else
        wilcox.test(vN, vT, exact = FALSE)$p.value
      lab <- if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "ns"
    } else lab <- "ns"
    pdat <- rbind(pdat, data.frame(x = 2 * i - 1.5, y = yb + ymax * 0.02, lab = lab))
    seg  <- rbind(seg, data.frame(x0 = 2 * i - 2 - 0.30, x1 = 2 * i - 1 + 0.30, y = yb))
  }

  main <- ggplot(df, aes(x = x, y = y, fill = tissue, group = x)) +
    geom_jitter(width = 0.17, height = 0, size = 0.1, colour = "black",
                alpha = 0.8, stroke = 0) +
    geom_violin(colour = "#4d4d4d", linewidth = 0.25, width = 0.46,
                scale = "width", trim = TRUE, alpha = 0.75) +
    scale_fill_manual(values = COND_COLORS, guide = "none") +
    geom_segment(data = seg, aes(x = x0, xend = x1, y = y, yend = y),
                 inherit.aes = FALSE, linewidth = 0.6) +
    geom_segment(data = seg, aes(x = x0, xend = x0, y = y - ymax * 0.04, yend = y),
                 inherit.aes = FALSE, linewidth = 0.6) +
    geom_segment(data = seg, aes(x = x1, xend = x1, y = y - ymax * 0.04, yend = y),
                 inherit.aes = FALSE, linewidth = 0.6) +
    geom_text(data = pdat, aes(x = x, y = y, label = lab),
              inherit.aes = FALSE, size = 2.2) +
    scale_x_continuous(breaks = pos, labels = ifelse(pos %% 2 == 0, "N", "T"),
                       limits = xr, expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, ymax * 1.22), clip = "off") +
    labs(x = NULL, y = "Expression Level", title = gene) +
    THEME +
    theme(axis.text.x = element_text(size = 7, angle = 45, hjust = 1, vjust = 1),
          axis.text.y = element_text(size = 7),
          plot.margin = margin(t = 6, r = 8, b = 3, l = 8))

  type_pos <- seq(0.5, by = 2, length.out = length(SIX))
  strip <- ggplot(data.frame(x = type_pos, lab = sub(" cells$", "", SIX)),
                  aes(x = x, y = 0.95, label = lab)) +
    geom_text(angle = 45, hjust = 1, vjust = 1, size = 2.3, colour = "black") +
    scale_x_continuous(limits = xr, expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    theme_void() +
    theme(plot.margin = margin(0, 8, 2, 8))

  list(main = main, strip = strip)
}

panel_C <- function(W = 4.6, H = 12.0, test = "mwu") {
  g <- ggdraw()
  n <- length(GENES); row_h <- H / n; strip_h <- 0.78; main_h <- row_h - strip_h
  for (i in seq_len(n)) {
    a <- panel_C_axis(GENES[i], test)
    ytop <- 1 - (i - 1) * row_h / H
    g <- g + draw_grob(grab_plot(a$main, W, main_h),
                       x = 0, y = ytop - main_h / H, width = 1, height = main_h / H)
    g <- g + draw_grob(grab_plot(a$strip, W, strip_h),
                       x = 0, y = ytop - row_h / H, width = 1, height = strip_h / H)
  }
  g
}

###############################################################################
# Panel D --- inferred interaction count / strength
###############################################################################
panel_D <- function() {
  d <- dat$panelD_ccc_summary
  d$tissue <- factor(d$tissue, levels = TISSUES)
  bar <- function(var, title) {
    vmax <- max(d[[var]]) * 1.16
    if (vmax <= 0) vmax <- 1
    ggplot(d, aes(x = tissue, y = .data[[var]], fill = tissue)) +
      geom_col(width = 0.62, colour = NA) +
      geom_text(aes(label = comma(round(.data[[var]])), vjust = -0.6), size = 2.9) +
      scale_fill_manual(values = COND_COLORS, guide = "none") +
      scale_y_continuous(limits = c(0, vmax), expand = c(0, 0)) +
      labs(x = NULL, y = NULL, title = title) +
      THEME +
      theme(axis.text.x = element_text(size = 8.5),
            axis.text.y = element_text(size = 7.5),
            plot.title = element_text(size = 9, face = "bold"))
  }
  bar("interactions", "Number of inferred\ninteractions") |
    bar("strength", "Interaction strength")
}

###############################################################################
# Panel E --- differential heatmaps; sender strip separated from row labels
###############################################################################
mat_from_long <- function(df, col) {
  m <- matrix(NA_real_, length(SIX), length(SIX), dimnames = list(SIX, SIX))
  for (i in seq_len(nrow(df))) {
    s <- df$source[i]; t <- df$target[i]
    if (s %in% SIX && t %in% SIX) m[s, t] <- df[[col]][i]
  }
  m
}
cnt_N <- mat_from_long(cnt, "Normal"); cnt_T <- mat_from_long(cnt, "Tumor")
str_N <- mat_from_long(strg, "Normal"); str_T <- mat_from_long(strg, "Tumor")

heat_df <- function(m) {
  d <- as.data.frame(as.table(m), stringsAsFactors = FALSE)
  names(d) <- c("sender", "receiver", "value")
  d$sender   <- factor(d$sender, levels = rev(SIX))
  d$receiver <- factor(d$receiver, levels = SIX)
  d
}

heat_panel <- function(m, title) {
  d <- heat_df(m)
  v <- max(abs(m), na.rm = TRUE); if (!is.finite(v) || v == 0) v <- 1
  n <- length(SIX)
  rows <- data.frame(y = factor(SIX, levels = rev(SIX)),
                     colour = unname(COLORS[SIX]))
  cols <- data.frame(x = factor(SIX, levels = SIX),
                     colour = unname(COLORS[SIX]))

  ggplot(d, aes(x = receiver, y = sender, fill = value)) +
    geom_tile(colour = "white", linewidth = 0.35) +
    # sender strip: flush against the left edge of the tile panel; row labels are
    # pushed further left (axis text right margin) so they no longer overlap it
    geom_segment(data = rows, aes(x = 0.30, xend = 0.04, y = y, yend = y,
                                  colour = colour),
                 linewidth = 2.6, inherit.aes = FALSE) +
    geom_segment(data = cols, aes(x = x, xend = x, y = n + 0.05, yend = n + 0.45,
                                  colour = colour),
                 linewidth = 2.6, inherit.aes = FALSE) +
    scale_colour_identity() +
    scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                         midpoint = 0, limits = c(-v, v), oob = squish, name = NULL) +
    coord_fixed(ratio = 1) +
    scale_x_discrete(drop = FALSE, expand = expansion(add = c(0.52, 0.12)),
                     labels = function(b) sub(" cells$", "", b)) +
    scale_y_discrete(drop = FALSE, expand = expansion(add = c(0.12, 0.62)),
                     labels = function(b) sub(" cells$", "", b)) +
    labs(x = "Targets (Receiver)", y = "Sources (Sender)", title = title) +
    THEME +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x = element_text(size = 6.8, angle = 90, hjust = 1, vjust = 0.5),
          axis.text.y = element_text(size = 6.8, margin = margin(r = 10, unit = "pt")),
          axis.title.y = element_text(size = 7.5, margin = margin(r = 12, unit = "pt")),
          panel.grid = element_blank(),
          legend.key.height = unit(6, "pt"), legend.key.width = unit(3.5, "pt"),
          legend.text = element_text(size = 6.5),
          plot.margin = margin(l = 16, r = 8, t = 8, b = 8),
          plot.title = element_text(size = 9, face = "bold", margin = margin(b = 4)))
}

panel_E <- function() {
  heat_panel(cnt_T - cnt_N, "Differential number of\ninteractions") |
    heat_panel(str_T - str_N, "Differential interaction strength")
}

###############################################################################
# Panel F --- patient-level per-gene Normal vs Tumor boxplots
###############################################################################
panel_F_axis <- function(gene, test = "mwu") {
  df <- pt[pt$gene == gene, ]
  df$tissue <- factor(df$tissue, levels = TISSUES)
  vN <- df$mean[df$tissue == "Normal"]
  vT <- df$mean[df$tissue == "Tumor"]
  if (length(vN) >= 3 && length(vT) >= 3) {
    p <- if (test == "welch")
      t.test(vN, vT, var.equal = FALSE)$p.value else
      wilcox.test(vN, vT, exact = FALSE)$p.value
  } else p <- NA_real_
  lab <- ct_stars(p)
  ymax <- max(df$mean, na.rm = TRUE); if (!is.finite(ymax) || ymax <= 0) ymax <- 1
  yb <- ymax * 1.12
  pdat <- data.frame(x = 1.5, y = yb + ymax * 0.02, lab = lab)
  seg  <- data.frame(x0 = 0.70, x1 = 2.30, y = yb)

  ggplot(df, aes(x = tissue, y = mean, fill = tissue)) +
    geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.75,
                 colour = "#4d4d4d", linewidth = 0.7) +
    geom_jitter(aes(colour = tissue), width = 0.16, height = 0, size = 1.4,
                stroke = 0, alpha = 0.9) +
    scale_fill_manual(values = COND_COLORS, guide = "none") +
    scale_colour_manual(values = COND_COLORS, guide = "none") +
    geom_segment(data = seg, aes(x = x0, xend = x1, y = y, yend = y),
                 inherit.aes = FALSE, linewidth = 0.6) +
    geom_segment(data = seg, aes(x = x0, xend = x0, y = y - ymax * 0.04, yend = y),
                 inherit.aes = FALSE, linewidth = 0.6) +
    geom_segment(data = seg, aes(x = x1, xend = x1, y = y - ymax * 0.04, yend = y),
                 inherit.aes = FALSE, linewidth = 0.6) +
    geom_text(data = pdat, aes(x = x, y = y, label = lab),
              inherit.aes = FALSE, size = 2.2) +
    coord_cartesian(ylim = c(0, ymax * 1.25), clip = "off") +
    labs(x = NULL, y = "Mean expression\n(per patient)", title = gene) +
    THEME +
    theme(axis.text.x = element_text(size = 8),
          axis.text.y = element_text(size = 7),
          plot.title = element_text(size = 9.5, face = "bold"))
}

panel_F <- function(test = "mwu") {
  wrap_plots(lapply(GENES, function(g) panel_F_axis(g, test)), nrow = 1)
}

###############################################################################
# Panel F cell-level --- pooled cells, four genes, Welch t two-sided
###############################################################################
CELLS_PER_GROUP <- 2000

panel_F_cell_axis <- function(gene) {
  df <- data.frame(tissue = genes$tissue, value = genes[[gene]])
  df <- df[df$tissue %in% TISSUES, ]
  df$tissue <- factor(df$tissue, levels = TISSUES)
  vN <- df$value[df$tissue == "Normal"]
  vT <- df$value[df$tissue == "Tumor"]
  p <- if (length(vN) >= 3 && length(vT) >= 3)
    t.test(vN, vT, var.equal = FALSE)$p.value else NA_real_
  lab <- ct_stars(p)

  sub <- do.call(rbind, lapply(TISSUES, function(ti) {
    d <- df[df$tissue == ti, ]
    if (nrow(d) > CELLS_PER_GROUP) d <- d[sample(seq_len(nrow(d)), CELLS_PER_GROUP), ]
    d
  }))

  ymax <- max(df$value, na.rm = TRUE); if (!is.finite(ymax) || ymax <= 0) ymax <- 1
  yb <- ymax * 1.12
  pdat <- data.frame(x = 1.5, y = yb + ymax * 0.02, lab = lab)
  seg  <- data.frame(x0 = 0.70, x1 = 2.30, y = yb)

  ggplot(df, aes(x = tissue, y = value, fill = tissue)) +
    geom_violin(colour = "#4d4d4d", linewidth = 0.25, width = 0.46,
                scale = "width", trim = TRUE, alpha = 0.75) +
    geom_jitter(data = sub, aes(colour = tissue), width = 0.16, height = 0,
                size = 0.6, stroke = 0, alpha = 0.5) +
    scale_fill_manual(values = COND_COLORS, guide = "none") +
    scale_colour_manual(values = COND_COLORS, guide = "none") +
    geom_segment(data = seg, aes(x = x0, xend = x1, y = y, yend = y),
                 inherit.aes = FALSE, linewidth = 0.6) +
    geom_segment(data = seg, aes(x = x0, xend = x0, y = y - ymax * 0.04, yend = y),
                 inherit.aes = FALSE, linewidth = 0.6) +
    geom_segment(data = seg, aes(x = x1, xend = x1, y = y - ymax * 0.04, yend = y),
                 inherit.aes = FALSE, linewidth = 0.6) +
    geom_text(data = pdat, aes(x = x, y = y, label = lab),
              inherit.aes = FALSE, size = 2.2) +
    coord_cartesian(ylim = c(0, ymax * 1.25), clip = "off") +
    labs(x = NULL, y = "Expression Level", title = gene) +
    THEME +
    theme(axis.text.x = element_text(size = 8),
          axis.text.y = element_text(size = 7),
          plot.title = element_text(size = 9.5, face = "bold"))
}

panel_F_cell <- function() {
  wrap_plots(lapply(GENES, panel_F_cell_axis), nrow = 1)
}

save_both <- function(plot, name, width, height, dpi = 400) {
  png_file <- file.path(fig_dir, paste0(name, ".png"))
  pdf_file <- file.path(fig_dir, paste0(name, ".pdf"))
  ggsave(png_file, plot, width = width, height = height, dpi = dpi, bg = "white",
         limitsize = FALSE)
  ggsave(pdf_file, plot, width = width, height = height, bg = "white",
         limitsize = FALSE)
  cat("saved", png_file, "\n")
}

# standalone panels only; composite multipanel intentionally not exported
save_both(panel_A(), paste0("fig_panelA_qc_", run), 7.4, 3.1)
save_both(panel_B(), paste0("fig_panelB_tsne_", run), 11.5, 5.8)
save_both(panel_C(), paste0("fig_panelC_genes_", run), 4.6, 12.0)
save_both(panel_C(test = "welch"), paste0("fig_panelC_genes_welch_", run), 4.6, 12.0)
save_both(panel_D(), paste0("fig_panelD_ccc_", run), 6.6, 3.4)
save_both(panel_E(), paste0("fig_panelE_diff_", run), 11.0, 5.2)
if (!is.null(pt)) {
  save_both(panel_F("mwu"), paste0("fig_panelF_patient_", run), 11.0, 3.6)
  save_both(panel_F("welch"), paste0("fig_panelF_patient_welch_", run), 11.0, 3.6)
  save_both(panel_F_cell(), paste0("fig_panelF_cell_welch_", run), 11.0, 3.6)
}

cat("done:", run, "\n")
