# ========== B6_plots.R ==========
# Panel B visualization output
# Nothing is recomputed here: every Z comes from B6 - so the values plotted are exactly those reported in
# B6 (and used in Panel C).

# libraries necessary for the script
library(here)
library(dplyr)
library(pheatmap)
library(RColorBrewer)

# Load common functions
source(here("doutorado", "rna-seq", "scripts", "00_common_functions.R"))

# Create output directories if they don't exist
dir.create(here("doutorado", "rna-seq", "B", "outputs", "plots"), recursive = TRUE, showWarnings = FALSE)

# ---- (1) Load robust Z (B6) and sample metadata ------------------------------
# per-sample Z (pathways x samples) and per-variant mean Z, from B6
res_cdd  <- readRDS(here("doutorado", "rna-seq", "B", "outputs", "tables", "robust_z_panelB_cdd.rds"))
res_rett <- readRDS(here("doutorado", "rna-seq", "B", "outputs", "tables", "robust_z_panelB_rett.rds"))

# stratum = isogenic family (line for CDD, mutation for Rett), saved by B1
meta_cdd <- readRDS(here("doutorado", "rna-seq", "B", "outputs", "tables", "sample_metadata_panelB_cdd.rds")) %>%
  dplyr::rename(sample_id = geo_accession) %>%
  dplyr::mutate(stratum = line, is_control = group == "Control")

meta_rett <- readRDS(here("doutorado", "rna-seq", "B", "outputs", "tables", "sample_metadata_panelB_rett.rds")) %>%
  dplyr::mutate(variant = ifelse(group == "Control", "control", mutation),
                stratum = mutation, is_control = group == "Control")

# stop if B6 output does not have the expected structure
stopifnot(all(c("z_matrix", "z_variant") %in% names(res_cdd)),
          all(c("z_matrix", "z_variant") %in% names(res_rett)))

# ---- (2) Plot helper ---------------------------------------------------------
# Cell-number colour by background: white on dark cells, near-black on light
text_col_for_fill <- function(fill, threshold = 0.5) {
  rgb <- grDevices::col2rgb(fill) / 255
  lum <- 0.299 * rgb[1, ] + 0.587 * rgb[2, ] + 0.114 * rgb[3, ]   # perceived luminance
  ifelse(lum < threshold, "white", "grey15")
}

# ---- (3) Heatmap: top pathways, each variant (Z vs isogenic control, B6) -----
num_top_pathways <- 30

plot_variant_heatmap <- function(res, meta, panel_label, tag, group_label, label_prefix = "") {
  variants <- colnames(res$z_variant)

  top_pathways_heatmap <- names(sort(apply(abs(res$z_variant), 1, max),
                                     decreasing = TRUE))[1:num_top_pathways]

  heatmap_matrix <- res$z_variant[top_pathways_heatmap, variants, drop = FALSE]

  col_labels <- paste0(label_prefix, variants) 

  z_cap <- ceiling(max(abs(heatmap_matrix)))

  # Real (uncapped) Z values for the cell labels
  heatmap_labels <- matrix(
    sprintf("%.3f", heatmap_matrix),
    nrow = nrow(heatmap_matrix),
    dimnames = dimnames(heatmap_matrix)
  )

  heatmap_colors <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)
  heatmap_breaks <- seq(-z_cap, z_cap, length.out = 101)

  hm <- pheatmap(
    heatmap_matrix,
    scale             = "none", 
    color             = heatmap_colors,
    breaks            = heatmap_breaks,
    cluster_rows      = TRUE,
    cluster_cols      = FALSE,
    show_colnames     = TRUE,
    labels_col        = col_labels,
    angle_col         = 45,
    labels_row        = clean_labels(rownames(heatmap_matrix)),
    display_numbers   = heatmap_labels,
    number_colors     = grey.colors(100, start = 0.2, end = 0.8),
    fontsize_row      = 8,
    border_color      = NA,
    main = paste(""),
    silent = TRUE
  )

  # recolour the cell numbers according to the cell fill
  mat_idx  <- which(hm$gtable$layout$name == "matrix")
  mat_grob <- hm$gtable$grobs[[mat_idx]]
  is_rect  <- vapply(mat_grob$children, inherits, logical(1), "rect")
  is_text  <- vapply(mat_grob$children, inherits, logical(1), "text")

  cell_fills <- mat_grob$children[[which(is_rect)]]$gp$fill   # same cell order as the numbers
  mat_grob$children[[which(is_text)]]$gp$col <- text_col_for_fill(cell_fills)
  hm$gtable$grobs[[mat_idx]] <- mat_grob

  gt <- add_group_brackets(hm, group_label, length(variants))
  save_heatmap(gt, here("doutorado", "rna-seq", "B", "outputs", "plots", paste0("B6_Heatmap_TopPathways_", tag, ".png")),
               width = 4500)

  invisible(heatmap_matrix)
}

hm_cdd  <- plot_variant_heatmap(res_cdd,  meta_cdd,  "B-CDD",  "CDD",  "CDD variants")
hm_rett <- plot_variant_heatmap(res_rett, meta_rett, "B-Rett", "Rett", "RTT variants")

# ---- (4) Quality control output ----------------------------------------------
message(paste("Heatmap pathways (CDD / Rett):", nrow(hm_cdd), "/", nrow(hm_rett)))
message(paste("Heatmap columns = variants (CDD / Rett):", ncol(hm_cdd), "/", ncol(hm_rett)))

# message to indicate successful completion of the script
message("\n✔ OK, all set — script B6_plots.R ran successfully (", format(Sys.time(), "%d/%m/%Y %H:%M"), ")")