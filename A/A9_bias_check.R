# ========== A9_bias_check.R ==========
# Bias checks for Panel A | resolve - TPM length bias in the 3'-DGE cohort change the participant's profile?
# and does the mere presence of the Rett cohort in the matrix change the participant's profile?

# libraries necessary for the script
library(here)
library(dplyr)
library(preprocessCore)
library(GSVA)
library(ggplot2)
library(dimensio)

# Load common functions (normalize_tpm_log2 is the same function used in A1)
source(here("doutorado", "rna-seq", "scripts", "00_common_functions.R"))

tables_dir <- here("doutorado", "rna-seq", "A", "outputs", "tables")
plots_dir  <- here("doutorado", "rna-seq", "A", "outputs", "plots")
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

# ---- (1) Load inputs saved by A1/A4/A8 ---------------------------------------
counts_matrix   <- readRDS(file.path(tables_dir, "counts_matrix_panelA.rds"))
gene_lengths    <- readRDS(file.path(tables_dir, "gene_lengths.rds"))
sample_metadata <- readRDS(file.path(tables_dir, "sample_metadata_panelA.rds"))
gene_sets_list  <- readRDS(file.path(tables_dir, "gene_sets_curated_panelA.rds"))
log2_original   <- readRDS(file.path(tables_dir, "log2_matrix_panelA.rds"))
z_original_a8   <- read.csv(file.path(tables_dir, "A7_Robust_Z_Scores.csv"))

participant_name <- sample_metadata$sample_id[sample_metadata$group == "p.(Val132Phe)"]
control_names    <- sample_metadata$sample_id[sample_metadata$group == "GSE234297"]
rett_names       <- sample_metadata$sample_id[sample_metadata$group == "GSE198856"]

# ---- (2) Build the log2 matrices for each run ---------------------------------
# (1) ORIGINAL: TPM in all samples
log2_tpm <- normalize_tpm_log2(counts_matrix, gene_lengths)

# must be identical to the original log2 matrix saved by A1
stopifnot(identical(dim(log2_tpm), dim(log2_original)))
message("Max difference vs A1 matrix: ",
        signif(max(abs(log2_tpm - log2_original[rownames(log2_tpm), colnames(log2_tpm)])), 3))

# (2) CPM_RETT
rett_counts <- counts_matrix[rownames(log2_tpm), rett_names, drop = FALSE]
rett_cpm    <- t(t(rett_counts) / colSums(rett_counts)) * 1e6
log2_cpm_rett <- log2_tpm
log2_cpm_rett[, rett_names] <- log2(rett_cpm + 1)

# (3) NO_RETT
log2_no_rett <- log2_tpm[, c(participant_name, control_names), drop = FALSE]

# ---- (3) Pipeline ----------------
run_panelA <- function(log2_matrix) {

  # A2: quantile normalization 
  matrix_norm <- normalize.quantiles(as.matrix(log2_matrix))
  dimnames(matrix_norm) <- dimnames(log2_matrix)

  # A4: length filter P10-P90 
  common_genes     <- intersect(rownames(matrix_norm), names(gene_lengths))
  lengths_filtered <- gene_lengths[common_genes]
  lower_bound <- quantile(lengths_filtered, probs = 0.1)
  upper_bound <- quantile(lengths_filtered, probs = 0.9)
  safe_genes  <- names(lengths_filtered)[lengths_filtered > lower_bound & lengths_filtered < upper_bound]
  matrix_curated <- matrix_norm[safe_genes, , drop = FALSE]

  # A5: GSVA 
  gsva_par <- gsvaParam(
    exprData = matrix_curated,
    geneSets = gene_sets_list,
    kcdf     = "Gaussian",
    maxDiff  = TRUE,
    minSize  = 10,
    maxSize  = 500
  )
  gsva_matrix <- gsva(gsva_par, verbose = FALSE)

  # A8: robust Z vs Healthy cohort
  control_matrix  <- gsva_matrix[, control_names, drop = FALSE]
  n_ctrl          <- ncol(control_matrix)
  control_medians <- apply(control_matrix, 1, median)
  control_mads    <- apply(control_matrix, 1, mad) * sqrt(n_ctrl / (n_ctrl - 1))
  control_mads[control_mads == 0] <- 1e-6

  participant_z <- (gsva_matrix[, participant_name] - control_medians) / control_mads

  rett_here   <- intersect(rett_names, colnames(gsva_matrix))
  rett_z_mean <- if (length(rett_here) > 0) {
    rowMeans((gsva_matrix[, rett_here, drop = FALSE] - control_medians) / control_mads)
  } else NULL

  list(z_participant = participant_z,
       z_rett_mean   = rett_z_mean,
       gsva_matrix   = gsva_matrix,
       matrix_norm   = matrix_norm,
       curated_genes = safe_genes)
}

res_original <- run_panelA(log2_tpm)
res_cpm_rett <- run_panelA(log2_cpm_rett)
res_no_rett  <- run_panelA(log2_no_rett)

#  ORIGINAL run must reproduce A8
z_a8   <- setNames(z_original_a8$Robust_Z_Participant, z_original_a8$Pathway)
shared <- intersect(names(z_a8), names(res_original$z_participant))
message("Max difference vs A8 participant Z: ",
        signif(max(abs(z_a8[shared] - res_original$z_participant[shared])), 3),
        " (A8 is rounded to 3 decimals, so values < 0.001 are expected)")

# ---- (4) Compare each run with the ORIGINAL -----------------------------------
z_cut <- 2
top_n <- 30   

compare_z <- function(z_ref, z_alt, label) {
  pw <- intersect(names(z_ref), names(z_alt))
  a <- z_ref[pw]; b <- z_alt[pw]

  top_a <- names(sort(abs(a), decreasing = TRUE))[1:top_n]
  top_b <- names(sort(abs(b), decreasing = TRUE))[1:top_n]

  dir_a <- ifelse(a >= z_cut, 1, ifelse(a <= -z_cut, -1, 0))
  dir_b <- ifelse(b >= z_cut, 1, ifelse(b <= -z_cut, -1, 0))
  flagged <- dir_a != 0 | dir_b != 0

  data.frame(
    Comparison       = label,
    Pathways         = length(pw),
    Spearman_rho     = round(cor(a, b, method = "spearman"), 3),
    Top30_shared     = paste0(length(intersect(top_a, top_b)), "/", top_n),
    AbsZ2_original   = sum(dir_a != 0),
    AbsZ2_alt        = sum(dir_b != 0),
    Same_class_pct   = round(100 * mean(dir_a[flagged] == dir_b[flagged]), 1),
    Sign_flips       = sum(dir_a * dir_b == -1),
    Median_abs_Z_change = round(median(abs(a - b)), 3),
    Max_abs_Z_change = round(max(abs(a - b)), 3)
  )
}

summary_df <- dplyr::bind_rows(
  compare_z(res_original$z_participant, res_cpm_rett$z_participant, "Participant: original x CPM in Rett"),
  compare_z(res_original$z_participant, res_no_rett$z_participant,  "Participant: original x without Rett"),
  compare_z(res_original$z_rett_mean,   res_cpm_rett$z_rett_mean,   "Rett mean: original x CPM in Rett")
)
print(summary_df, row.names = FALSE)
write.csv(summary_df, file.path(tables_dir, "A9_bias_check_summary.csv"), row.names = FALSE)

# Per-pathway table, ranked by the original participant |Z|
pw <- Reduce(intersect, list(names(res_original$z_participant),
                             names(res_cpm_rett$z_participant),
                             names(res_no_rett$z_participant)))
per_pathway <- data.frame(
  Pathway                = pw,
  Z_Participant_original = round(res_original$z_participant[pw], 3),
  Z_Participant_CPM_Rett = round(res_cpm_rett$z_participant[pw], 3),
  Z_Participant_no_Rett  = round(res_no_rett$z_participant[pw], 3),
  Z_Rett_Mean_original   = round(res_original$z_rett_mean[pw], 3),
  Z_Rett_Mean_CPM_Rett   = round(res_cpm_rett$z_rett_mean[pw], 3)
) %>%
  mutate(Rank_original = rank(-abs(Z_Participant_original), ties.method = "first"),
         Rank_CPM_Rett = rank(-abs(Z_Participant_CPM_Rett), ties.method = "first"),
         Rank_no_Rett  = rank(-abs(Z_Participant_no_Rett),  ties.method = "first")) %>%
  arrange(Rank_original)
write.csv(per_pathway, file.path(tables_dir, "A9_bias_check_per_pathway.csv"), row.names = FALSE)

# ---- (5) Plots: TPM x CPM in the Rett cohort ---------------------------------
# (a) direct effect: Rett cohort mean Z | (b) indirect effect: participant Z
library(patchwork)

scatter_z <- function(x, y, xlab, ylab, title, row) {
  df <- data.frame(x = x, y = y)
  ggplot(df, aes(x, y)) +
    geom_hline(yintercept = c(-z_cut, z_cut), linetype = "dashed", colour = "grey60") +
    geom_vline(xintercept = c(-z_cut, z_cut), linetype = "dashed", colour = "grey60") +
    geom_abline(slope = 1, intercept = 0, colour = "#B03A7A") +
    geom_point(alpha = 0.35, size = 0.8, colour = "#1F4E9C") +
    labs(title = title,
         subtitle = sprintf("Spearman rho = %s | same class (|Z| \u2265 2) = %s%% | sign flips = %s",
                            summary_df$Spearman_rho[row],
                            summary_df$Same_class_pct[row],
                            summary_df$Sign_flips[row]),
         x = xlab, y = ylab) +
    coord_equal() +
    theme_minimal(base_size = 11)
}

p_rett <- scatter_z(per_pathway$Z_Rett_Mean_original, per_pathway$Z_Rett_Mean_CPM_Rett,
                    "Robust Z (TPM)", "Robust Z (CPM)",
                    "(a) Rett cohort mean (GSE198856)", 3)

p_part <- scatter_z(per_pathway$Z_Participant_original, per_pathway$Z_Participant_CPM_Rett,
                    "Robust Z (TPM in all samples)", "Robust Z (CPM in Rett cohort)",
                    "(b) p.(Val132Phe)", 1)

ggsave(file.path(plots_dir, "A9_TPM_vs_CPM_Rett.png"),
       p_rett + p_part, width = 12, height = 6.2, dpi = 300)

# ---- (6) PCA of the fully recomputed NO_RETT run (true "pure" scenario) -------
grp_col <- c("p.(Val132Phe)" = "red", "GSE234297" = "#2C7BB6")
grp_pch <- c("p.(Val132Phe)" = 18,    "GSE234297" = 16)

gsva_pure   <- res_no_rett$gsva_matrix
pca_pure    <- pca(t(gsva_pure), center = TRUE, scale = TRUE)
groups_pure <- sample_metadata$group[match(colnames(gsva_pure), sample_metadata$sample_id)]
present     <- sort(unique(groups_pure))

legend_groups <- c("p.(Val132Phe)", "GSE234297")
legend_labels <- c("p.(Val132Phe)", "Healthy cohort (GSE234297)")

png(file.path(plots_dir, "A9_PCA_no_Rett_recomputed.png"), width = 2400, height = 1600, res = 300)

# wide right margin: legend sits OUTSIDE the plot
op <- par(mar = c(5, 4, 4, 11))

viz_individuals(
  x = pca_pure,
  extra_quali = groups_pure,
  ellipse = list(level = 0.95, type = "tolerance"),
  color  = unname(grp_col[present]),
  symbol = unname(grp_pch[present]),
  main = "Pure, recomputed (p.(Val132Phe) + Healthy cohort)",
  legend = NULL
)

legend(x = par("usr")[2], y = par("usr")[4], xpd = TRUE, bty = "n",
       legend = legend_labels,
       col    = unname(grp_col[legend_groups]),
       pch    = unname(grp_pch[legend_groups]),
       title  = "Cohort", cex = 0.9)

par(op)
dev.off()

# ---- (7) Gene length distribution after the P10-P90 cut (A4) -----------------
# Same genes and the same cut as run_panelA()/A4: lengths of all genes in the matrix,
# split into kept (strictly between P10 and P90) and removed
len_genes <- intersect(rownames(log2_tpm), names(gene_lengths))
len_vec   <- gene_lengths[len_genes]
lb <- quantile(len_vec, probs = 0.1)
ub <- quantile(len_vec, probs = 0.9)

len_df <- data.frame(
  gene   = len_genes,
  length = as.numeric(len_vec),
  status = factor(ifelse(len_vec > lb & len_vec < ub, "P10-P90", "Removed"),
                  levels = c("P10-P90", "Removed"))
)

n_kept  <- sum(len_df$status == "P10-P90")
n_total <- nrow(len_df)

p_len <- ggplot(len_df, aes(x = length, fill = status)) +
  geom_histogram(bins = 80, colour = NA) +
  geom_vline(xintercept = c(lb, ub), linetype = "dashed", colour = "#B03A7A") +
  annotate("text", x = lb, y = Inf, label = paste0("P10 = ", format(round(lb), big.mark = ","), " bp"),
           hjust = 1.05, vjust = 1.5, size = 3.5, colour = "#B03A7A") +
  annotate("text", x = ub, y = Inf, label = paste0("P90 = ", format(round(ub), big.mark = ","), " bp"),
           hjust = -0.05, vjust = 1.5, size = 3.5, colour = "#B03A7A") +
  scale_x_log10(labels = scales::label_comma()) +
  scale_fill_manual(values = c("P10-P90" = "#1F4E9C", "Removed" = "grey75")) +
  labs(title = "Gene length distribution",
       subtitle = sprintf("%s of %s genes kept (%.1f%%)",
                          format(n_kept, big.mark = ","), format(n_total, big.mark = ","),
                          100 * n_kept / n_total),
       x = "Gene length (bp, log10 scale)", y = "Number of genes", fill = NULL) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top")

ggsave(file.path(plots_dir, "A9_gene_length_distribution_cut.png"), p_len, width = 7.5, height = 5, dpi = 300)

message("Length cut | P10 = ", round(lb), " bp | P90 = ", round(ub), " bp | kept ", n_kept, "/", n_total)

# ---- (8) Expression distribution before x after the length cut ----------------
# ORIGINAL run: quantile-normalized log2 matrix (A2) with all genes vs only the
# genes kept by the P10-P90 filter (A4), one density curve per sample
mat_before   <- res_original$matrix_norm
mat_after    <- mat_before[res_original$curated_genes, , drop = FALSE]
sample_group <- sample_metadata$group[match(colnames(mat_before), sample_metadata$sample_id)]

stage_levels <- c("Before length cut", "After length cut")
dist_df <- rbind(
  data.frame(sample = rep(colnames(mat_before), each = nrow(mat_before)),
             group  = rep(sample_group,         each = nrow(mat_before)),
             stage  = stage_levels[1],
             value  = as.vector(mat_before)),
  data.frame(sample = rep(colnames(mat_after), each = nrow(mat_after)),
             group  = rep(sample_group,        each = nrow(mat_after)),
             stage  = stage_levels[2],
             value  = as.vector(mat_after))
)
dist_df$stage <- factor(dist_df$stage, levels = stage_levels)

# Per-sample summary: median, IQR and Kolmogorov-Smirnov D (0 = identical distributions).
# With thousands of genes the KS p-value is always tiny, so only D (effect size) is reported.
dist_summary <- do.call(rbind, lapply(seq_len(ncol(mat_before)), function(j) {
  b <- mat_before[, j]; a <- mat_after[, j]
  data.frame(
    Sample        = colnames(mat_before)[j],
    Group         = sample_group[j],
    Genes_before  = length(b),
    Genes_after   = length(a),
    Median_before = round(median(b), 3),
    Median_after  = round(median(a), 3),
    IQR_before    = round(IQR(b), 3),
    IQR_after     = round(IQR(a), 3),
    KS_D          = round(unname(suppressWarnings(ks.test(b, a)$statistic)), 3)
  )
}))
write.csv(dist_summary, file.path(tables_dir, "A9_expression_distribution_length_cut.csv"), row.names = FALSE)

ks_by_group <- dist_summary %>%
  group_by(Group) %>%
  summarise(median_D = median(KS_D), max_D = max(KS_D), .groups = "drop")
print(ks_by_group)

p_dist <- ggplot(dist_df, aes(x = value, colour = stage, group = interaction(sample, stage))) +
  geom_density(linewidth = 0.35) +
  facet_wrap(~ group, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = c("Before length cut" = scales::alpha("#000000", 0.45),
                                 "After length cut"  = scales::alpha("#3ab3ce", 0.45))) +
  guides(colour = guide_legend(override.aes = list(alpha = 1, linewidth = 1))) +
  labs(title = "log2 expression per sample: before x after the P10-P90 length cut",
       subtitle = sprintf("KS D per sample (before x after): median %.3f | max %.3f",
                          median(dist_summary$KS_D), max(dist_summary$KS_D)),
       x = "log2 expression (quantile-normalized)", y = "Density", colour = NULL) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top")

ggsave(file.path(plots_dir, "A9_expression_distribution_before_after_length_cut.png"),
       p_dist, width = 7.5, height = 8, dpi = 300)

rm(dist_df)

# message to indicate successful completion of the script
message("\n✔ OK, all set — script A9_bias_check.R ran successfully (", format(Sys.time(), "%d/%m/%Y %H:%M"), ")")