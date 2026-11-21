# ===== run_analysis.R =====
# Runs the full pipeline, in order

library(here)

# ===== Panel A =====
source(here("doutorado", "rna-seq", "A", "A1_quantification_tpm_log2.R"))
source(here("doutorado", "rna-seq", "A", "A2_normalization_quantil.R"))
source(here("doutorado", "rna-seq", "A", "A3_anchor_check.R"))
source(here("doutorado", "rna-seq", "A", "A4_geneset_curation.R"))
source(here("doutorado", "rna-seq", "A", "A5_GSVA.R"))
source(here("doutorado", "rna-seq", "A", "A6_PCA.R"))
source(here("doutorado", "rna-seq", "A", "A6b_stability.R"))
source(here("doutorado", "rna-seq", "A", "A7_z_robust.R"))
source(here("doutorado", "rna-seq", "A", "A8_plots.R"))
source(here("doutorado", "rna-seq", "A", "A9_bias_check.R"))


# ===== Panel B =====
source(here("doutorado", "rna-seq", "B", "B1_quantification_tpm_log2.R"))
source(here("doutorado", "rna-seq", "B", "B2_geneset_curation.R"))
source(here("doutorado", "rna-seq", "B", "B3_GSVA.R"))
source(here("doutorado", "rna-seq", "B", "B4_PCA.R"))
source(here("doutorado", "rna-seq", "B", "B5_z_robust.R"))
source(here("doutorado", "rna-seq", "B", "B6_plots.R"))

# ===== Panel C =====
source(here("doutorado", "rna-seq", "C", "C1_concordance_ab.R"))
source(here("doutorado", "rna-seq", "C", "C2_heatmap_integrated.R"))
source(here("doutorado", "rna-seq", "C", "C3_pathway_network.R"))


# message to indicate successful completion of the full pipeline
message("\n✔ OK, all set — full pipeline ran successfully (", format(Sys.time(), "%d/%m/%Y %H:%M"), ")")