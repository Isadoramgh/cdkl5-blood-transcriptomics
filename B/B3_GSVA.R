# ========== B3_GSVA.R ==========
# Same GSVA as A5, run SEPARATELY on each sub-panel (the two are never merged) 
# gene-by-sample expression matrix -> gene-set-by-sample enrichment score matrix, allowing pathway-level comparisons.

#libraries necessary for the script
library(here)
library(GSVA)

# ---- (1) Load the Curated Matrices -----------------------------------------
# Length-filtered log2(TPM+1) matrices and the gene sets (from B2)
matrix_curated_cdd  <- readRDS(here("doutorado", "rna-seq", "B", "outputs", "tables", "log2_matrix_panelB_cdd_curated.rds"))
matrix_curated_rett <- readRDS(here("doutorado", "rna-seq", "B", "outputs", "tables", "log2_matrix_panelB_rett_curated.rds"))
gene_sets_list      <- readRDS(here("doutorado", "rna-seq", "B", "outputs", "tables", "gene_sets_curated_panelB.rds"))

# ---- (2) Build GSVA Parameter Objects --------------------------------------
# Same settings as A5
gsva_par_cdd <- gsvaParam(
  exprData = matrix_curated_cdd,
  geneSets = gene_sets_list,
  kcdf     = "Gaussian",
  maxDiff  = TRUE,
  minSize = 10,
  maxSize = 500
)

gsva_par_rett <- gsvaParam(
  exprData = matrix_curated_rett,
  geneSets = gene_sets_list,
  kcdf     = "Gaussian",
  maxDiff  = TRUE, 
  minSize = 10, 
  maxSize = 500
)

# ---- (3) Run GSVA ----------------------------------------------------------
# Enrichment score of each gene set in each sample, based on the internal gene ranks of that sample.
gsva_matrix_cdd  <- gsva(gsva_par_cdd)
gsva_matrix_rett <- gsva(gsva_par_rett)

# ---- (4) Save the GSVA Matrices --------------------------------------------
saveRDS(gsva_matrix_cdd,  here("doutorado", "rna-seq", "B", "outputs", "tables", "gsva_matrix_panelB_cdd.rds"))
saveRDS(gsva_matrix_rett, here("doutorado", "rna-seq", "B", "outputs", "tables", "gsva_matrix_panelB_rett.rds"))

# ---- (5) Quality Control Output --------------------------------------------
message(paste("[B-CDD]  Input samples:", ncol(gsva_matrix_cdd),
              "| Pathways successfully scored:", nrow(gsva_matrix_cdd)))
message(paste("[B-Rett] Input samples:", ncol(gsva_matrix_rett),
              "| Pathways successfully scored:", nrow(gsva_matrix_rett)))

# message to indicate successful completion of the script
message("\n✔ OK, all set — script B3_GSVA.R ran successfully (", format(Sys.time(), "%d/%m/%Y %H:%M"), ")")
