# ========== A3_anchor_check.R ==========
# Empirical sanity check (only validation).
# Verifies if the rank structure survived the cross-platform quantile normalization by ensuring classic blood genes remain highly ranked in all samples 

# library necessary for the script
library(here)

# ---- (1) Load the Normalized Matrix ----------------------------------------
matrix_norm <- readRDS(here("doutorado", "rna-seq", "A", "outputs", "tables", "log2_matrix_panelA_quant.rds"))

# ---- (2) Define Anchor Genes -----------------------------------------------
anchor_genes <- c(
  "ENSG00000244734", # HBB
  "ENSG00000206172", # HBA1
  "ENSG00000188536", # HBA2
  "ENSG00000075624", # ACTB
  "ENSG00000142541"  # RPL13A
)

# Ensure the genes exist in your current matrix to avoid subscript out of bounds errors
valid_anchors <- intersect(anchor_genes, rownames(matrix_norm))

# ---- (3) Calculate Global Ranks --------------------------------------------
# We calculate the rank for EVERY gene across EVERY sample.
rank_matrix <- apply(matrix_norm, 2, function(x) rank(-x, ties.method = "average"))

# ---- (4) Extract and Inspect Anchor Ranks ----------------------------------
# Isolate the ranks of our anchor genes
anchor_ranks <- rank_matrix[valid_anchors, , drop = FALSE]

print(anchor_ranks)

# ---- (5) Output for Methodology Text ---------------------------------------
# Calculate the median rank for these genes 
median_ranks <- apply(anchor_ranks, 1, median)

print(median_ranks)

# ---- (6) Quality Control Output --------------------------------------------
message(paste("Total genes evaluated:", nrow(matrix_norm)))

# message to indicate successful completion of the script
message("\n✔ OK, all set — script A3_anchor_check.R ran successfully (", format(Sys.time(), "%d/%m/%Y %H:%M"), ")")