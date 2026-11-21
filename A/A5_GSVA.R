# ========== A5_GSVA.R ==========
# Perform Gene Set Variation Analysis (GSVA) on the curated matrix | transforms the gene-by-sample expression matrix - 
# gene-set-by-sample enrichment score matrix, allowing pathway-level comparisons.

# libraries necessary for the script
library(here)
library(GSVA)

# ---- (1) Load the Curated Matrix -------------------------------------------
# Load the length-filtered, quantile-normalized matrix (from A4)
matrix_curated <- readRDS(here("doutorado", "rna-seq", "A","outputs", "tables", "log2_matrix_panelA_curated.rds"))
gene_sets_list <- readRDS(here("doutorado", "rna-seq", "A","outputs", "tables", "gene_sets_curated_panelA.rds"))


# ---- (2) Build GSVA Parameter Object ---------------------------------------
gsva_par <- gsvaParam(
  exprData = matrix_curated,
  geneSets = gene_sets_list,
  kcdf     = "Gaussian",
  maxDiff  = TRUE, 
  minSize  = 10,
  maxSize  = 500
)
 
# ---- (3) Run GSVA ----------------------------------------------------------
# gene set across each sample based on the internal gene ranks.
gsva_matrix <- gsva(gsva_par)
 
# ---- (4) Save the GSVA Matrix ----------------------------------------------
saveRDS(gsva_matrix, here("doutorado", "rna-seq", "A","outputs", "tables", "gsva_matrix_panelA.rds"))
 
# ---- (5) Quality Control Output --------------------------------------------
message(paste("Input samples:", ncol(gsva_matrix)))
message(paste("Pathways successfully scored:", nrow(gsva_matrix)))

# message to indicate successful completion of the script
message("\n✔ OK, all set — script A5_GSVA.R ran successfully (", format(Sys.time(), "%d/%m/%Y %H:%M"), ")")

