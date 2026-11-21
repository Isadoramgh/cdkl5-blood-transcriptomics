# ========== A6b_stability.R ==========
# Assess whether the spatial relationship (distance) between the N=1 Participant and the Healthy cohort is driven by biology, not by the batch effect introduced by the Rett cohort (3'-DGE).

# libraries necessary for the script
library(here)
library(dplyr)
library(dimensio)

# Create output directories if they don't exist
dir.create(here("doutorado", "rna-seq", "A", "outputs", "plots"), recursive = TRUE, showWarnings = FALSE)

# ---- (1) Load GSVA Matrix and Sample Metadata -------------------------------
gsva_matrix <- readRDS(here("doutorado", "rna-seq", "A","outputs", "tables", "gsva_matrix_panelA.rds"))

# Sample group labels
sample_metadata <- readRDS(here("doutorado", "rna-seq", "A","outputs", "tables", "sample_metadata_panelA.rds"))

rett_gsms    <- sample_metadata$sample_id[sample_metadata$group == "GSE198856"]
control_gsms <- sample_metadata$sample_id[sample_metadata$group == "GSE234297"]

# dimensio assigns colors/symbols to the groups 
grp_col <- c("p.(Val132Phe)" = "red", "GSE234297" = "#2C7BB6", "GSE198856" = "#7B3294")
grp_pch <- c("p.(Val132Phe)" = 18,    "GSE234297" = 16,        "GSE198856" = 17)

# ---- (2) Scenario A: Pure Technology (No Rett Cohort) ----------------------
pure_samples <- setdiff(colnames(gsva_matrix), rett_gsms)
matrix_pure <- gsva_matrix[, pure_samples]

pca_pure <- pca(t(matrix_pure), center = TRUE, scale = TRUE)

# Grouping vector for Scenario A
names_pure   <- colnames(matrix_pure)
groups_pure  <- sample_metadata$group[match(names_pure, sample_metadata$sample_id)]
pure_present <- sort(unique(groups_pure))

# ---- (3) Scenario B: Mixed Technology (Full Cohort) ------------------------
pca_mixed <- pca(t(gsva_matrix), center = TRUE, scale = TRUE)

# Grouping vector for Scenario B
names_mixed   <- colnames(gsva_matrix)
groups_mixed  <- sample_metadata$group[match(names_mixed, sample_metadata$sample_id)]
mixed_present <- sort(unique(groups_mixed))


# ---- (4) Visualize Side-by-Side and Save -----------------------------------
legend_groups <- c("p.(Val132Phe)", "GSE234297", "GSE198856")
legend_labels <- c("p.(Val132Phe)", "Healthy cohort (GSE234297)", "RTT cohort (GSE198856)")

png(here("doutorado", "rna-seq", "A", "outputs", "plots", "A06b_PCA_Stability_Test.png"),
    width = 3900, height = 1600, res = 300)

# 1 row x 2 columns, with an outer right margin reserved for the legend
par(mfrow = c(1, 2), oma = c(0, 0, 0, 11))

# Plot 1: Pure
viz_individuals(
  x = pca_pure,
  extra_quali = groups_pure,
  ellipse = list(level = 0.95, type = "tolerance"),
  color  = unname(grp_col[pure_present]),
  symbol = unname(grp_pch[pure_present]),
  main = "Scenario A: Pure (p.(Val132Phe) + Healthy cohort)",
  legend = NULL
)

# Plot 2: Mixed
viz_individuals(
  x = pca_mixed,
  extra_quali = groups_mixed,
  ellipse = list(level = 0.95, type = "tolerance"),
  color  = unname(grp_col[mixed_present]),
  symbol = unname(grp_pch[mixed_present]),
  main = "Scenario B: Mixed (Added RTT cohort)",
  legend = NULL
)

# Overlay an empty full-device plot and place the shared legend in the outer margin
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot.new()
legend("right", inset = 0.01, bty = "n", xpd = NA,
       legend = legend_labels,
       col    = unname(grp_col[legend_groups]),
       pch    = unname(grp_pch[legend_groups]),
       title  = "Groups", cex = 0.9)

# Reset plotting parameters and close device
par(mfrow = c(1, 1))
dev.off()

# message to indicate successful completion of the script
message("\n✔ OK, all set — script A6b_stability.R ran successfully (", format(Sys.time(), "%d/%m/%Y %H:%M"), ")")