# ========== C1_concordance_AB.R ==========
# Concordance between Panel A (blood) and  Panel B (organoids)
# Nothing is merged: each Z-score was computed in its own panel against its own baseline 
# Outputs: C1_Concordance_PanelA_PanelB.csv, C1_Correlation_PanelA_PanelB.csv, concordance_panelAB.rds (used by C2 and C3)

# libraries necessary for the script
library(here)
library(dplyr)
library(tibble)


# Create output directories if they don't exist
dir.create(here("doutorado", "rna-seq", "C", "outputs", "tables"), recursive = TRUE, showWarnings = FALSE)

# |Z| threshold used only to call a pathway "changed" and its direction
z_cut <- 2

# ---- (1) Load Panel A and Panel B robust Z ----------------------------------
z_A <- read.csv(here("doutorado", "rna-seq", "A", "outputs", "tables", "A7_Robust_Z_Scores.csv"))

zv_cdd  <- readRDS(here("doutorado", "rna-seq", "B", "outputs", "tables", "robust_z_panelB_cdd.rds"))$z_variant
zv_rett <- readRDS(here("doutorado", "rna-seq", "B", "outputs", "tables", "robust_z_panelB_rett.rds"))$z_variant

# ---- (2) Keep the pathways present in all three sources ---------------------
common_pathways <- Reduce(intersect, list(z_A$Pathway, rownames(zv_cdd), rownames(zv_rett)))

cdd_cols  <- paste0("CDD_",  colnames(zv_cdd))    
rett_cols <- paste0("Rett_", colnames(zv_rett))  

tab <- data.frame(
  Pathway         = common_pathways,
   Z_Patient_A     = z_A$Robust_Z_Participant[match(common_pathways, z_A$Pathway)],
  Z_RettCohort_A  = z_A$Robust_Z_Rett_Mean[match(common_pathways, z_A$Pathway)],
  zv_cdd[common_pathways, , drop = FALSE],
  zv_rett[common_pathways, , drop = FALSE],
  check.names = FALSE
)
colnames(tab) <- c("Pathway", "Z_Patient_A", "Z_RettCohort_A", cdd_cols, rett_cols)

# ---- (3) Direction of the patient and agreement with each organoid variant --
# direction of the patient: +1 up, -1 down, 0 within |Z| < z_cut
patient_dir <- ifelse(tab$Z_Patient_A >= z_cut, 1, ifelse(tab$Z_Patient_A <= -z_cut, -1, 0))

# an organoid variant "agrees" when it passes |Z| >= z_cut in the SAME direction
n_agree <- function(cols) {
  m <- as.matrix(tab[, cols, drop = FALSE])
  rowSums(abs(m) >= z_cut & sign(m) == patient_dir & patient_dir != 0)
}
tab$N_CDD_Agree  <- n_agree(cdd_cols)    
tab$N_Rett_Agree <- n_agree(rett_cols)   

# any organoid variant moves, even if the patient does not
any_organoid <- rowSums(abs(as.matrix(tab[, c(cdd_cols, rett_cols)])) >= z_cut) > 0

tab$Class <- dplyr::case_when(
  patient_dir != 0 & tab$N_CDD_Agree == length(cdd_cols) ~ "CDD_core",       # patient + all CDD variants
  patient_dir != 0 & tab$N_CDD_Agree >= 1                ~ "CDD_partial",    # patient + some CDD variants
  patient_dir != 0                                       ~ "Patient_only",   # no organoid CDD variant agrees
  any_organoid                                           ~ "Organoid_only",  # organoids move, patient does not
  TRUE                                                   ~ "no_change"
)
tab$Class <- factor(tab$Class, levels = c("CDD_core", "CDD_partial", "Patient_only",
                                          "Organoid_only", "no_change"))

tab$Shared_With_Rett <- tab$N_Rett_Agree >= 1
tab$Support          <- tab$N_CDD_Agree + tab$N_Rett_Agree

# ---- (4) Rank and save ------------------------------------------------------
z_cols <- c("Z_Patient_A", "Z_RettCohort_A", cdd_cols, rett_cols)
tab[, z_cols] <- round(tab[, z_cols], 3)

tab <- tab %>%
  dplyr::arrange(Class, desc(Support), desc(abs(Z_Patient_A))) %>%
  tibble::remove_rownames()
cor_mat <- round(cor(tab[, z_cols], method = "spearman"), 3)

print(table(tab$Class))
print(cor_mat[c("Z_Patient_A", "Z_RettCohort_A"), ])

# ---- (5) Save Results -------------------------------------------------------
write.csv(tab,     here("doutorado", "rna-seq", "C", "outputs", "tables", "C1_Concordance_PanelA_PanelB.csv"), row.names = FALSE)
write.csv(cor_mat, here("doutorado", "rna-seq", "C", "outputs", "tables", "C1_Correlation_PanelA_PanelB.csv"))
saveRDS(list(table = tab, cdd_cols = cdd_cols, rett_cols = rett_cols),
        here("doutorado", "rna-seq", "C", "outputs", "tables", "concordance_panelAB.rds"))

# ---- (6) Quality control output ----------------------------------------------
message("Common pathways: ", nrow(tab))

# message to indicate successful completion of the script
message("✔ OK, all set — script C1_concordance_AB.R ran successfully (", format(Sys.time(), "%d/%m/%Y %H:%M"), ")")