# ========== C2_heatmap_integrated.R ==========
# Integrated heatmap: participant (A8) and organoid variants (B6) robust Z for the top pathways

# libraries necessary for the script
library(here)
library(dplyr)
library(pheatmap)
library(RColorBrewer)

# Load common functions
source(here("doutorado", "rna-seq", "scripts", "00_common_functions.R"))

# Create output directories if they don't exist
dir.create(here("doutorado", "rna-seq", "C", "outputs", "plots"), recursive = TRUE, showWarnings = FALSE)

num_top_pathways <- 30

# ---- (1) Load the C1 table (A8 + B6 values, already assembled) --------------
dat       <- readRDS(here("doutorado", "rna-seq", "C", "outputs", "tables", "concordance_panelAB.rds"))
tab       <- dat$table
cdd_cols  <- dat$cdd_cols
rett_cols <- dat$rett_cols

# top pathways by participant |Z| (any class), same criterion as A9
sel <- tab %>%
  dplyr::arrange(desc(abs(Z_Patient_A))) %>%
  head(num_top_pathways)

# ---- (2) Matrix: participant | RTT cohort mean | CDD variants | Rett variants -
z_cols <- c("Z_Patient_A", "Z_RettCohort_A", cdd_cols, rett_cols)
heatmap_matrix <- as.matrix(sel[, z_cols])
rownames(heatmap_matrix) <- sel$Pathway
colnames(heatmap_matrix) <- c("p.(Val132Phe)", "RTT cohort mean",
                              sub("^CDD_", "", cdd_cols), paste0(sub("^Rett_", "", rett_cols)))

# brackets only for the organoid groups; Panel A columns are named by their own labels
group_names <- c("", "", "CDD organoids", "RTT organoids")
group_sizes <- c(1, 1, length(cdd_cols), length(rett_cols))
gaps        <- cumsum(group_sizes)[-length(group_sizes)]

# every column named at 45 degrees
labels_col <- colnames(heatmap_matrix)

z_cap <- ceiling(max(abs(heatmap_matrix[, "p.(Val132Phe)"]), na.rm = TRUE))

# Colour scale follows the participant; larger |Z| (organoids) get the darkest colour
# instead of grey (out of breaks). Cell labels below keep the real values.
heatmap_fill <- pmin(pmax(heatmap_matrix, -z_cap), z_cap)


# Real (uncapped) Z values for the cell labels
heatmap_labels <- matrix(
  sprintf("%.3f", heatmap_matrix),
  nrow = nrow(heatmap_matrix),
  dimnames = dimnames(heatmap_matrix)
)

heatmap_colors <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(100)
heatmap_breaks <- seq(-z_cap, z_cap, length.out = 101)


# ---- (3) Heatmap -------------------------------------------------------------
hm <- pheatmap(
  heatmap_fill,
  scale             = "none",  # each column already Z-scored vs its own baseline
  color             = heatmap_colors,
  breaks            = heatmap_breaks,
  cluster_rows      = TRUE,
  cluster_cols      = FALSE,
  gaps_col          = gaps,
  show_colnames     = TRUE,
  labels_col        = labels_col,
  angle_col         = 45,
  labels_row        = clean_labels(rownames(heatmap_matrix)),
  display_numbers   = heatmap_labels,
  number_colors     = grey.colors(100, start = 0.2, end = 0.8),
  fontsize_row      = 12,
  fontsize_col      = 12,
  fontsize_number   = 10.5,
  border_color      = NA,
  main = "",
  silent = TRUE
)
# ---- Cell-number colour by background: white on dark cells, near-black on light
text_col_for_fill <- function(fill, threshold = 0.5) {
  rgb <- grDevices::col2rgb(fill) / 255
  lum <- 0.299 * rgb[1, ] + 0.587 * rgb[2, ] + 0.114 * rgb[3, ]   # perceived luminance
  ifelse(lum < threshold, "white", "grey15")
}

mat_idx <- which(hm$gtable$layout$name == "matrix")
mat_grob <- hm$gtable$grobs[[mat_idx]]
is_rect <- vapply(mat_grob$children, inherits, logical(1), "rect")
is_text <- vapply(mat_grob$children, inherits, logical(1), "text")

cell_fills <- mat_grob$children[[which(is_rect)]]$gp$fill   # same cell order as the numbers
mat_grob$children[[which(is_text)]]$gp$col <- text_col_for_fill(cell_fills)
hm$gtable$grobs[[mat_idx]] <- mat_grob

gt <- add_group_brackets(hm, group_names, group_sizes, gaps)
save_heatmap(gt, here("doutorado", "rna-seq", "C", "outputs", "plots", "C2_Heatmap_Integrated_PanelA_PanelB.png"),
             width = 5000)

# ---- (4) Quality Control Output --------------------------------------------
message("Heatmap pathways: ", nrow(heatmap_matrix), " | columns: ", ncol(heatmap_matrix))

# message to indicate successful completion of the script
message("✔ OK, all set — script C2_heatmap_integrated.R ran successfully (", format(Sys.time(), "%d/%m/%Y %H:%M"), ")")