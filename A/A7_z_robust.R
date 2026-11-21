# ========== A7_z_robust.R ==========
# Calculate the Robust Z-score for the N=1 participant AND for each RTT participant, standardizing everyone against the pure Healthy cohort baseline.

# libraries necessary for the script
library(here)
library(dplyr)
library(tibble)

# Create output directories if they don't exist
dir.create(here("doutorado", "rna-seq", "A", "outputs", "tables"), recursive = TRUE, showWarnings = FALSE)

# ---- (1) Load FULL GSVA Matrix and Sample Metadata --------------------------
gsva_matrix     <- readRDS(here("doutorado", "rna-seq", "A", "outputs", "tables", "gsva_matrix_panelA.rds"))
sample_metadata <- readRDS(here("doutorado", "rna-seq", "A", "outputs", "tables", "sample_metadata_panelA.rds"))

# Separate the Participant, Healthy and RTT cohorts 
participant_name  <- sample_metadata$sample_id[sample_metadata$group == "p.(Val132Phe)"]
control_names <- intersect(colnames(gsva_matrix), sample_metadata$sample_id[sample_metadata$group == "GSE234297"])
rett_names    <- intersect(colnames(gsva_matrix), sample_metadata$sample_id[sample_metadata$group == "GSE198856"])

stopifnot(length(participant_name) == 1, length(control_names) >= 3, length(rett_names) >= 1)

# Transform the GSVA matrix into separate vectors/matrices for each group
participant_vector <- gsva_matrix[, participant_name]
control_matrix <- gsva_matrix[, control_names, drop = FALSE]
rett_matrix    <- gsva_matrix[, rett_names, drop = FALSE]

# ---- (2) Define the "Normal Baseline" (Using only Healthy) ----------------
n_ctrl          <- ncol(control_matrix)
control_medians <- apply(control_matrix, 1, median)
control_mads    <- apply(control_matrix, 1, mad)  * sqrt(n_ctrl / (n_ctrl - 1))
  
# Safety net: Prevent division by zero
control_mads[control_mads == 0] <- 1e-6

# ---- (3) Calculate Robust Z-Scores vs Control -------------------------------
# Participant Z-score
participant_z <- (participant_vector - control_medians) / control_mads

# Z-score of EACH RTT participant (same Control baseline for every RTT sample):
# subtract the control median from each RTT column, then divide by control MAD
rett_z_matrix <- (rett_matrix - control_medians) / control_mads

# Average Z-score of the RTT cohort (mean of the per-participant Z above)
rett_z_mean <- rowMeans(rett_z_matrix)

# ---- (4) Build Results Table ------------------------------------------------
# One column per RTT participant: Robust_Z_RTT_<sample_id>
rett_z_df <- as.data.frame(round(rett_z_matrix, 3))
colnames(rett_z_df) <- paste0("Robust_Z_Rett_", rett_names)

# Ranked by absolute deviation of the participant -- highest-ranked pathways first.
z_results_df <- data.frame(
  Pathway                  = rownames(gsva_matrix),
  Control_Median           = round(control_medians, 3),
  Participant_Score        = round(participant_vector, 3),
  Robust_Z_Participant     = round(participant_z, 3),
  Robust_Z_Rett_Mean       = round(rett_z_mean, 3),  
    rett_z_df,
  check.names = FALSE
) %>%
  arrange(desc(abs(Robust_Z_Participant))) %>%
  remove_rownames()

# ---- (5) Save Results --------------------------------------------------------
write.csv(z_results_df, here("doutorado", "rna-seq", "A", "outputs", "tables", "A7_Robust_Z_Scores.csv"), row.names = FALSE)

# ---- (6) Pathway counts: |Z| >= 2, up / down vs Healthy cohort ----------------------
# Same pathways for everyone (GSVA scores all samples on the same gene sets); selection by |Z| is per sample
z_cut <- 2

count_dev <- function(zvec, name) {
  data.frame(
    Sample          = name,
    Total_pathways  = length(zvec),
    Selected_absZ   = sum(abs(zvec) >= z_cut),
    Up_vs_Healthy   = sum(zvec >=  z_cut),
    Down_vs_Healthy = sum(zvec <= -z_cut)
  )
}

counts_df <- dplyr::bind_rows(
  count_dev(participant_z, "p.(Val132Phe)"),
  dplyr::bind_rows(lapply(rett_names, function(s) count_dev(rett_z_matrix[, s], s))),
  count_dev(rett_z_mean, "Rett cohort (mean Z)")
)

write.csv(counts_df, here("doutorado", "rna-seq", "A", "outputs", "tables",
                          "A7_Counts_absZ2_UpDown.csv"), row.names = FALSE)

print(counts_df, row.names = FALSE)

# ---- (7) Quality control output ----------------------------------------------
rett_counts <- counts_df[counts_df$Sample %in% rett_names, ]
message("Participant |Z| >= 2: ", counts_df$Selected_absZ[1],
        " (up ", counts_df$Up_vs_Healthy[1], " | down ", counts_df$Down_vs_Healthy[1], ")")
message("Rett per participant |Z| >= 2: median ", median(rett_counts$Selected_absZ),
        " (range ", min(rett_counts$Selected_absZ), "-", max(rett_counts$Selected_absZ), ")",
        " | median up ", median(rett_counts$Up_vs_Healthy),
        " | median down ", median(rett_counts$Down_vs_Healthy))
message("Pathways: ", nrow(z_results_df), " | RTT participants: ", length(rett_names),
        " | Controls: ", length(control_names))

# message to indicate successful completion of the script
message("\n✔ OK, all set — script A7_z_robust.R ran successfully (", format(Sys.time(), "%d/%m/%Y %H:%M"), ")")