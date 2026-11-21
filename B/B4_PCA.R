# ========== B4_PCA.R ==========
# Perform PCA on the GSVA enrichment scores (same approach as A6), one PCA  per sub-panel, 

# libraries necessary for the script
library(here)
library(dplyr)
library(dimensio)

# Create output directories if they don't exist
dir.create(here("doutorado", "rna-seq", "B", "outputs", "plots"), recursive = TRUE, showWarnings = FALSE)

# ---- (1) Load GSVA Matrices and Sample Metadata -----------------------------
# Matrix: pathways (rows) x samples (columns)
gsva_cdd  <- readRDS(here("doutorado", "rna-seq", "B", "outputs", "tables", "gsva_matrix_panelB_cdd.rds"))
gsva_rett <- readRDS(here("doutorado", "rna-seq", "B", "outputs", "tables", "gsva_matrix_panelB_rett.rds"))

# stratum = isogenic family (line for CDD, mutation for Rett), saved by B1
meta_cdd <- readRDS(here("doutorado", "rna-seq", "B", "outputs", "tables", "sample_metadata_panelB_cdd.rds")) %>%
  dplyr::rename(sample_id = geo_accession) %>%
  dplyr::mutate(stratum = line, is_control = group == "Control")

meta_rett <- readRDS(here("doutorado", "rna-seq", "B", "outputs", "tables", "sample_metadata_panelB_rett.rds")) %>%
  dplyr::mutate(variant = ifelse(group == "Control", "control", mutation),
                stratum = mutation, is_control = group == "Control")

# ---- (2) Function: PCA + plot (same call as A6) -----------------------------
plot_pca <- function(gsva_matrix, meta, file, title) {

  # Prepare data for PCA, using the dimensio engine
  pca_input <- t(gsva_matrix)
  pca_res   <- pca(pca_input, center = TRUE, scale = TRUE)

  # Assign groups by looking up each sample in the metadata
  meta   <- meta[match(rownames(pca_input), meta$sample_id), ]
  groups <- ifelse(meta$is_control, paste(meta$stratum, "control"), meta$variant)

  # dimensio assigns colours/symbols to groups in alphabetical order,
  # so the group table is sorted alphabetically (same scheme as A6/A9).
  strata_cols <- c("#D7301F", "#2C7BB6", "#1B9E77")
  strata      <- sort(unique(meta$stratum))
  pal         <- setNames(strata_cols[seq_along(strata)], strata)

  grp_df <- data.frame(group = groups, stratum = meta$stratum, is_control = meta$is_control) %>%
    dplyr::distinct() %>%
     dplyr::arrange(group, .locale = "en")
  groups <- factor(groups, levels = grp_df$group)
  grp_col <- unname(pal[grp_df$stratum])
  grp_pch <- ifelse(grp_df$is_control, 1, 17)

  draw <- function() {
    op <- par(mar = c(5, 4, 4, 13))   # wide right margin: legend sits OUTSIDE the plot
    on.exit(par(op))

    viz_individuals(
      x = pca_res,
      extra_quali = groups,
      color  = grp_col,
      symbol = grp_pch,
      main   = title,
      legend = NULL
    )

    legend(x = par("usr")[2], y = par("usr")[4], xpd = TRUE, bty = "n",
           legend = grp_df$group, col = grp_col, pch = grp_pch,
           title = "Sample", cex = 0.85)
  }

  draw()                                              
  png(file, width = 3000, height = 1800, res = 300) 
  draw()
  dev.off()
}

# ---- (3) Run for each sub-panel --------------------------------------------
plot_pca(gsva_cdd,  meta_cdd,  here("doutorado", "rna-seq", "B", "outputs", "plots", "B4_PCA_panelB_cdd.png"),
         "B-CDD: variants vs own isogenic control (GSE319077)")
plot_pca(gsva_rett, meta_rett, here("doutorado", "rna-seq", "B", "outputs", "plots", "B4_PCA_panelB_rett.png"),
         "B-Rett: variants vs own isogenic control (GSE318601)")

# message to indicate successful completion of the script
message("\n✔ OK, all set — script B4_PCA.R ran successfully (", format(Sys.time(), "%d/%m/%Y %H:%M"), ")")