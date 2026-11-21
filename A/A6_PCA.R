# ========== A6_PCA.R ==========
# Perform Principal Component Analysis (PCA) on the GSVA enrichment scores.
# Visually assesses the spatial clustering of the N=1 participant relative to the Healthy cohort and Rett cohort based on pathway activity.

# libraries necessary for the script
library(here)
library(dplyr)
library(dimensio)

# Create output directories if they don't exist
dir.create(here("doutorado", "rna-seq", "A", "outputs", "plots"),recursive = TRUE,showWarnings = FALSE)


# ---- (1) Load GSVA Matrix and Sample Metadata -------------------------------
# Matrix: pathways (rows) x samples (columns)
gsva_matrix <- readRDS(here("doutorado", "rna-seq", "A","outputs", "tables", "gsva_matrix_panelA.rds"))
# Sample group labels saved by A1
sample_metadata <- readRDS(here("doutorado", "rna-seq", "A","outputs", "tables", "sample_metadata_panelA.rds"))
 
# ---- (2) Prepare Data for PCA ----------------------------------------------
pca_input <- t(gsva_matrix)
 
# Run PCA using dimensio engine
pca_res <- pca(pca_input, center = TRUE, scale = TRUE)


# ---- (3) Build Plotting Dataframe ------------------------------------------
# Extract sample names to map them to their respective cohorts
sample_names <- rownames(pca_input)
 
# Assign groups by looking up each sample's group in sample_metadata
groups <- sample_metadata$group[match(sample_names, sample_metadata$sample_id)]
 
# dimensio assigns colors/symbols to the groups 
grp_col <- c("p.(Val132Phe)" = "red", "GSE234297" = "#2C7BB6", "GSE198856" = "#7B3294")
grp_pch <- c("p.(Val132Phe)" = 18,    "GSE234297" = 16,        "GSE198856" = 17)
grp_present <- sort(unique(groups))

# ---- (4) Visualize PCA ------------------------------------------------------
viz_individuals(
  x = pca_res,
  extra_quali = groups,
  ellipse = list(level = 0.95, type = "tolerance"),
 color  = unname(grp_col[grp_present]),
  symbol = unname(grp_pch[grp_present]),
  legend = list(x = "bottomright", title = "Cohort")
)
 
dev.off()

# message to indicate successful completion of the script
message("\n✔ OK, all set — script A6_PCA.R ran successfully (", format(Sys.time(), "%d/%m/%Y %H:%M"), ")")