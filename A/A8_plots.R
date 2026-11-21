# ========== A8_plots.R ==========
# Panel A visualization output 
# Nothing is recomputed here: every Z comes from A8_Robust_Z_Scores.csv

# libraries necessary for the script
library(here)
library(dplyr)
library(pheatmap)
library(RColorBrewer)

# Load common functions
source(here("doutorado", "rna-seq", "scripts", "00_common_functions.R"))

# Create output directories if they don't exist
dir.create(here("doutorado", "rna-seq", "A", "outputs", "plots"), recursive = TRUE, showWarnings = FALSE)

# ---- (1) Load sample metadata, and A7 robust Z -----------------
sample_metadata <- readRDS(here("doutorado", "rna-seq", "A", "outputs", "tables", "sample_metadata_panelA.rds"))
z_results       <- read.csv(here("doutorado", "rna-seq", "A", "outputs", "tables", "A7_Robust_Z_Scores.csv"))

# warning if any of the expected columns are missing, or if any pathways are missing from the GSVA matrix 
stopifnot(all(c("Robust_Z_Participant", "Robust_Z_Rett_Mean") %in% colnames(z_results)))

# ---- (2) Heatmap: top pathways, Participant and Rett cohort (Z vs Control, A7) --
# Both columns were already compared with the healthy cohort in A8, so the Healthy cohort define the zero and are not plotted
num_top_pathways <- 30

top_rows <- z_results %>%
  arrange(desc(abs(Robust_Z_Participant))) %>%
  slice_head(n = num_top_pathways)

patient_name <- sample_metadata$sample_id[sample_metadata$group == "p.(Val132Phe)"]
rett_names   <- sample_metadata$sample_id[sample_metadata$group == "GSE198856"]
rett_cols    <- paste0("Robust_Z_Rett_", rett_names)   
stopifnot(all(rett_cols %in% colnames(z_results)))

heatmap_matrix <- as.matrix(top_rows[, c("Robust_Z_Participant", rett_cols)])
rownames(heatmap_matrix) <- top_rows$Pathway
colnames(heatmap_matrix) <- c("p.(Val132Phe)", rett_names)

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
  gaps_col          = 1,
  show_colnames     = TRUE,
  labels_col        = colnames(heatmap_matrix),   
  angle_col         = 45,
  labels_row        = clean_labels(rownames(heatmap_matrix)),
  display_numbers   = heatmap_labels,
  number_colors     = grey.colors(100, start = 0.2, end = 0.8),
  fontsize_row      = 10,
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


  gt <- add_group_brackets(hm, c("", "RTT cohort"), c(1, length(rett_names)), gaps = 1)
 save_heatmap(gt, here("doutorado", "rna-seq", "A", "outputs", "plots", "A8_Heatmap_TopPathways.png"),
             width = 4500)

# ---- (3) Quality control output ----------------------------------------------
message(paste("Heatmap pathways:", nrow(heatmap_matrix)))
message(paste("Heatmap columns (participant + each Rett participant):", ncol(heatmap_matrix)))

# message to indicate successful completion of the script
message("\n✔ OK, all set — script A8_plots.R ran successfully (", format(Sys.time(), "%d/%m/%Y %H:%M"), ")")