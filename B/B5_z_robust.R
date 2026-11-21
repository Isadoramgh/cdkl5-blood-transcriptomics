# ========== B5_z_robust.R ==========
# Calculate Robust Z-score of every sample against the isogenic controls of
# ITS OWN line (CDD) or mutation (Rett)

# libraries necessary for the script
library(here)
library(dplyr)
library(tibble)


# Create output directories if they don't exist
dir.create(here("doutorado", "rna-seq", "B", "outputs", "tables"), recursive = TRUE, showWarnings = FALSE)

# |Z| threshold used to count deviating pathways (same as A8)
z_cut <- 2

# ---- (1) Load GSVA Matrices and Sample Metadata ---------------------------------------------------------
gsva_cdd   <- readRDS(here("doutorado", "rna-seq", "B", "outputs", "tables", "gsva_matrix_panelB_cdd.rds"))
gsva_rett  <- readRDS(here("doutorado", "rna-seq", "B", "outputs", "tables", "gsva_matrix_panelB_rett.rds"))

meta_cdd <- readRDS(here("doutorado", "rna-seq", "B", "outputs", "tables", "sample_metadata_panelB_cdd.rds")) %>%
  dplyr::rename(sample_id = geo_accession) %>%
  dplyr::mutate(stratum = line, is_control = group == "Control")
 
meta_rett <- readRDS(here("doutorado", "rna-seq", "B", "outputs", "tables", "sample_metadata_panelB_rett.rds")) %>%
  dplyr::mutate(variant = ifelse(group == "Control", "control", mutation),
                stratum = mutation, is_control = group == "Control")
 
# ---- (2) Robust Z function --------------------------------------------------
robust_z_variants <- function(gsva_matrix, meta) {
  meta   <- meta[match(colnames(gsva_matrix), meta$sample_id), ]
  strata <- unique(meta$stratum)
  centers <- sapply(strata, function(s) {
    apply(gsva_matrix[, meta$is_control & meta$stratum == s, drop = FALSE], 1, median)
  })
  resid <- do.call(cbind, lapply(strata, function(s) {
    idx <- which(meta$is_control & meta$stratum == s)
    n   <- length(idx)
    (gsva_matrix[, idx, drop = FALSE] - centers[, s]) * sqrt(n / (n - 1))
  }))
  pooled_mad <- apply(resid, 1, mad)
  pooled_mad[pooled_mad == 0] <- 1e-6
  z_matrix <- (gsva_matrix - centers[, meta$stratum]) / pooled_mad
  variants <- unique(meta$variant[!meta$is_control])
  z_variant <- sapply(variants, function(v) {
    rowMeans(z_matrix[, meta$variant == v, drop = FALSE])
  })
 
  list(z_matrix = z_matrix, z_variant = z_variant)
}
 
# ---- (3) Pathway counts: |Z| >= 2, up / down vs Control --------------------
count_dev <- function(zvec, name) {
  data.frame(
    Sample          = name,
    Total_pathways  = length(zvec),
    Selected_absZ   = sum(abs(zvec) >= z_cut),
    Up_vs_Control   = sum(zvec >=  z_cut),
    Down_vs_Control = sum(zvec <= -z_cut)
  )
}
 
count_panel <- function(res, meta) {
  dplyr::bind_rows(lapply(colnames(res$z_variant), function(v) {
    var_ids <- meta$sample_id[meta$variant == v]
    var_ids <- var_ids[var_ids %in% colnames(res$z_matrix)]
    dplyr::bind_rows(
      dplyr::bind_rows(lapply(var_ids, function(s) count_dev(res$z_matrix[, s], s))),
      count_dev(res$z_variant[, v], paste0(v, " (mean Z)"))
    )
  }))
}
 
# ---- (4) Run for each sub-panel ---------------------------------------------
res_cdd  <- robust_z_variants(gsva_cdd,  meta_cdd)
res_rett <- robust_z_variants(gsva_rett, meta_rett)
 
counts_cdd  <- count_panel(res_cdd,  meta_cdd)
counts_rett <- count_panel(res_rett, meta_rett)
 
print(counts_cdd,  row.names = FALSE)
print(counts_rett, row.names = FALSE)
 
# Spearman correlation of the Z profiles between variants (descriptive)
cor_cdd  <- round(cor(res_cdd$z_variant,  method = "spearman"), 3)
cor_rett <- round(cor(res_rett$z_variant, method = "spearman"), 3)
 
print(cor_cdd)
print(cor_rett)
 
# ---- (5) Save Results -------------------------------------------------------
write.csv(counts_cdd,  here("doutorado", "rna-seq", "B", "outputs", "tables", "B5_Counts_absZ2_UpDown_CDD.csv"),  row.names = FALSE)
write.csv(counts_rett, here("doutorado", "rna-seq", "B", "outputs", "tables", "B5_Counts_absZ2_UpDown_Rett.csv"), row.names = FALSE)
write.csv(cor_cdd,  here("doutorado", "rna-seq", "B", "outputs", "tables", "B5_Variant_Correlation_CDD.csv"))
write.csv(cor_rett, here("doutorado", "rna-seq", "B", "outputs", "tables", "B5_Variant_Correlation_Rett.csv"))
 
saveRDS(res_cdd,  here("doutorado", "rna-seq", "B", "outputs", "tables", "robust_z_panelB_cdd.rds"))
saveRDS(res_rett, here("doutorado", "rna-seq", "B", "outputs", "tables", "robust_z_panelB_rett.rds"))
 
# message to indicate successful completion of the script
message("\n✔ OK, all set — script B5_z_robust.R ran successfully (", format(Sys.time(), "%d/%m/%Y %H:%M"), ")")