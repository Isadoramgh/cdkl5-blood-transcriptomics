# ========== C4_outputs_allpanels_csv.R ==========
## Supplementary Material 3: all supplementary tables of Panels A, B and C, renumbered as Table S1, S2, ...
# Nothing is recalculated: each table is read as saved by its own script and written again as CSV


# libraries necessary for the script
library(here)


# Create output directories if they don't exist
dir.create(here("doutorado", "rna-seq", "C", "outputs", "tables"), recursive = TRUE, showWarnings = FALSE)

# folder with the tables of each panel (A, B or C)
tables_dir <- function(panel) here("doutorado", "rna-seq", panel, "outputs", "tables")

# ---- (1) List the tables available in each panel ----------------------------
# run once to see the file names and fill the manifest in (2)
for (p in c("A", "B", "C")) {
  message("\nPanel ", p, ":")
  print(list.files(tables_dir(p), pattern = "\\.csv$"))
}

# ---- (2) Manifest: the ORDER of the rows defines the numbering -------------
# Panel A first, then B, then C | edit titles if needed
manifest <- data.frame(
  rbind(
    # Panel A (blood)
    c("A", "A7_Robust_Z_Scores.csv",                     "Panel A: pathway robust Z-scores of the participant and RTT cohort vs. healthy cohort"),
    c("A", "A7_Counts_absZ2_UpDown.csv",                 "Panel A: number of pathways with |Z| >= 2 (up/down) vs. healthy cohort"),
    c("A", "A9_expression_distribution_length_cut.csv", "Panel A: expression distribution before and after the P10-P90 gene length filter"),
    c("A", "A9_bias_check_summary.csv",                 "Panel A: robustness of robust Z-scores to RTT normalization (TPM vs. CPM) and to the RTT cohort"),
    c("A", "A9_bias_check_per_pathway.csv",             "Panel A: pathway robust Z-scores under TPM, CPM (RTT cohort) and without the RTT cohort"),
    # Panel B (organoids)
    c("B", "B5_Counts_absZ2_UpDown_CDD.csv",             "Panel B: number of pathways with |Z| >= 2 (up/down) per CDD variant vs. isogenic control"),
    c("B", "B5_Counts_absZ2_UpDown_Rett.csv",            "Panel B: number of pathways with |Z| >= 2 (up/down) per RTT variant vs. isogenic control"),
    c("B", "B5_Variant_Correlation_CDD.csv",             "Panel B: Spearman correlation of pathway robust Z-scores between CDD variants"),
    c("B", "B5_Variant_Correlation_Rett.csv",            "Panel B: Spearman correlation of pathway robust Z-scores between RTT variants"),
    # Panel C (integration)
    c("C", "C1_Concordance_PanelA_PanelB.csv",           "Panel C: concordance of pathway robust Z-scores between Panel A (blood) and Panel B (organoids)"),
    c("C", "C1_Correlation_PanelA_PanelB.csv",           "Panel C: Spearman correlation of pathway robust Z-scores between Panel A and Panel B"),
    c("C", "C3_Network_Nodes.csv",                       "Panel C: pathways (nodes) of the pathway network"),
    c("C", "C3_Network_Edges.csv",                       "Panel C: pathway similarity (edges) of the pathway network"),
    c("C", "C3_Network_Genes.csv",                       "Panel C: genes of the network pathways and their robust Z-scores in each panel")
  ),
  stringsAsFactors = FALSE
)
colnames(manifest) <- c("panel", "file", "title")

# columns used only for plotting, removed from the supplementary tables
drop_cols <- c("label_txt")

manifest$table_id <- paste0("Table S", seq_len(nrow(manifest)))
manifest$path     <- file.path(sapply(manifest$panel, tables_dir), manifest$file)

# stop if any file of the manifest does not exist
missing <- manifest$path[!file.exists(manifest$path)]
if (length(missing) > 0) stop("Files not found:\n", paste(missing, collapse = "\n"))

# ---- (3) Output folder -------------------------------------------------------
sm3_dir <- here("doutorado", "rna-seq", "C", "outputs", "tables", "Supplementary_Material_3")
unlink(sm3_dir, recursive = TRUE)   # start clean, so old tables do not stay in the folder
dir.create(sm3_dir, recursive = TRUE, showWarnings = FALSE)

# ---- (4) One CSV per table ---------------------------------------------------
# file name = table number (Table_S1.csv, ...), content = table as saved by its own script
manifest$out_file <- paste0(gsub(" ", "_", manifest$table_id), ".csv")

for (i in seq_len(nrow(manifest))) {
  df <- read.csv(manifest$path[i], check.names = FALSE, stringsAsFactors = FALSE)
  df <- df[, !(colnames(df) %in% drop_cols), drop = FALSE]
  colnames(df)[colnames(df) == ""] <- "Variable"   # row names of the correlation matrices

  write.csv(df, file.path(sm3_dir, manifest$out_file[i]), row.names = FALSE)

  message(manifest$table_id[i], " <- ", manifest$file[i], " (", nrow(df), " rows x ", ncol(df), " cols)")
}

# ---- (5) Contents: table number, title and source of each table -------------
contents <- data.frame(Table  = manifest$table_id,
                       File   = manifest$out_file,
                       Panel  = manifest$panel,
                       Title  = manifest$title,
                       Source = manifest$file)
write.csv(contents, file.path(sm3_dir, "Contents.csv"), row.names = FALSE)

# ---- (6) Save Results -------------------------------------------------------
# a single zip file to upload as Supplementary Material 3
zip_file <- here("doutorado", "rna-seq", "C", "outputs", "tables", "Supplementary_Material_3.zip")
unlink(zip_file)
zip(zip_file, files = list.files(sm3_dir, full.names = TRUE), flags = "-j")

# ---- (7) Quality control output ----------------------------------------------
message("Tables in Supplementary Material 3: ", nrow(manifest))

# message to indicate successful completion of the script
message("✔ OK, all set — script C4_outputs_allpanels_csv.R ran successfully (", format(Sys.time(), "%d/%m/%Y %H:%M"), ")")