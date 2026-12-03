#!/usr/bin/env Rscript
# Bundle the plot-level data of one analysis run into a single .rds for R users.
# usage: Rscript 08_make_rds.R <run> <n_genes> <stage_dir> <results_dir> <out_file>

args <- commandArgs(trailingOnly = TRUE)
run      <- args[1]
n_genes  <- as.integer(args[2])
stage    <- args[3]
resdir   <- args[4]
outfile  <- args[5]

rd <- function(prefix) {
  f <- file.path(stage, paste0(prefix, "_", run, ".csv"))
  if (!file.exists(f)) return(NULL)
  read.csv(f, stringsAsFactors = FALSE, check.names = FALSE,
           fileEncoding = "UTF-8", encoding = "UTF-8")
}
rd_mat <- function(prefix) {
  f <- file.path(stage, paste0(prefix, "_", run, ".csv"))
  if (!file.exists(f)) return(NULL)
  read.csv(f, row.names = 1, stringsAsFactors = FALSE, check.names = FALSE,
           fileEncoding = "UTF-8", encoding = "UTF-8")
}

qc   <- rd("qc")
tsne <- rd("tsne")
gen  <- rd("genes")
gmean <- rd("gene_mean")
gpct  <- rd("gene_pct")
cnt   <- rd("ccc_counts")
strg  <- rd("ccc_strength")
ctt   <- rd_mat("celltype_tissue")
comp  <- rd("composition")

annot_file <- file.path(resdir, paste0("cluster_annotation_", run, ".csv"))
annot <- if (file.exists(annot_file))
  read.csv(annot_file, stringsAsFactors = FALSE, fileEncoding = "UTF-8",
           encoding = "UTF-8") else NULL

six <- c("B cells", "T cells", "Myeloid cells", "Fibroblasts", "Plasma cells",
         "Epithelial cells", "Endothelial cells")
ctfile <- file.path(resdir, paste0("celltype_set_", run, ".txt"))
if (file.exists(ctfile)) {
  s <- trimws(readLines(ctfile, warn = FALSE))
  s <- s[nzchar(s)]
  if (length(s)) six <- s
}

# ---- panel D / E matrices (7 x 7, source -> target), Normal vs Tumor
to_mat <- function(df, col) {
  if (is.null(df)) return(NULL)
  m <- matrix(NA_real_, length(six), length(six), dimnames = list(six, six))
  for (i in seq_len(nrow(df))) {
    s <- df$source[i]; t <- df$target[i]
    if (s %in% six && t %in% six) m[s, t] <- df[[col]][i]
  }
  m
}
cnt_N <- to_mat(cnt, "Normal"); cnt_T <- to_mat(cnt, "Tumor")
str_N <- to_mat(strg, "Normal"); str_T <- to_mat(strg, "Tumor")
diff_cnt <- cnt_T - cnt_N
diff_str <- str_T - str_N

ccc_panelD <- data.frame(
  tissue = c("Normal", "Tumor"),
  interactions = c(sum(cnt_N, na.rm = TRUE), sum(cnt_T, na.rm = TRUE)),
  strength = c(round(sum(str_N, na.rm = TRUE), 1), round(sum(str_T, na.rm = TRUE), 1)),
  stringsAsFactors = FALSE)

meta <- list(
  dataset = run,
  n_cells = nrow(qc),
  n_genes = n_genes,
  tissues = sort(unique(qc$tissue)),
  celltypes = sort(unique(tsne$celltype)),
  samples = sort(unique(qc$sample)),
  note = "panel A/B/C data are cell-level; panel D/E data are source->target matrices over the 7 major cell types (Normal vs Tumor only)")

out <- list(
  meta = meta,
  panelA_qc = qc,
  panelB_tsne = tsne,
  panelC_genes = gen,
  panelC_mean_by_celltype_tissue = gmean,
  panelC_pct_by_celltype_tissue = gpct,
  panelD_ccc_summary = ccc_panelD,
  panelE_counts_by_pair = cnt,
  panelE_strength_by_pair = strg,
  panelE_counts_matrix_normal = cnt_N,
  panelE_counts_matrix_tumor = cnt_T,
  panelE_strength_matrix_normal = str_N,
  panelE_strength_matrix_tumor = str_T,
  panelE_diff_counts_tumor_minus_normal = diff_cnt,
  panelE_diff_strength_tumor_minus_normal = diff_str,
  celltype_by_tissue = ctt,
  composition_per_sample = comp,
  cluster_annotation = annot
)

saveRDS(out, file = outfile, compress = "gzip")
cat("saved", outfile, "\n")
cat("  cells:", nrow(qc), " genes:", n_genes, "\n")
cat("  objects:", paste(names(out), collapse = ", "), "\n")
