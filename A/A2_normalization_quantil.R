# ========== A2_normalization_quantil.R ==========
# Harmonize expression distributions across different sequencing platforms (full-length vs. 3'-DGE) 
# while preserving the internal gene ranking for downstream GSVA analysis.

#libraries necessary for the script
library(here)
library(preprocessCore)

# ---- (1) Load the unified log2 matrix --------------------------------------
# Import the merged file saved at the end of the A1 script
log2_matrix_panelA <- readRDS(here("doutorado", "rna-seq", "A","outputs", "tables", "log2_matrix_panelA.rds"))

# ---- (2) Quantile Normalization --------------------------------------------
# This step ensures that the expression distributions are comparable across samples, which is crucial for downstream analyses like GSVA.
matrix_norm <- normalize.quantiles(as.matrix(log2_matrix_panelA))

# Restore the names immediately by copying them from the original matrix
dimnames(matrix_norm) <- dimnames(log2_matrix_panelA)

# ---- (3) Save the normalized data ------------------------------------------
saveRDS(matrix_norm, here("doutorado", "rna-seq", "A", "outputs", "tables", "log2_matrix_panelA_quant.rds"))

# message to indicate successful completion of the script
message("\n✔ OK, all set — script A2_normalization_quantil.R ran successfully (", format(Sys.time(), "%d/%m/%Y %H:%M"), ")")