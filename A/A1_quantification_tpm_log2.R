# ========== A1_quantification_tpm_log2.R ==========
# Panel A (Blood) -- Participant p.(Val132Phe) x GSE234297 (Healthy cohort) x GSE198856 (Rett cohort)
# Import the GEO medata and the participant counts, compute gene length, compute TPM, and log2(TPM+1) for all samples.
# Output: log2_matrix_panelA (genes x samples)

#libraries necessary for the script
library(here)
library(dplyr)
library(tidyverse)
library(GEOquery)

# Load common functions
source(here("doutorado", "rna-seq", "scripts", "00_common_functions.R"))

# Create output directories if they don't exist
dir.create(here("doutorado", "rna-seq", "A", "outputs", "tables"), recursive = TRUE, showWarnings = FALSE)

# ---- (1) GEO metadata exploration: GSE198856 (RTT cohort) ------------------------
options(timeout = 600)
gse_rett <- get_geo_metadata("GSE198856")
head(gse_rett)

# check the real column names before selecting 
colnames(gse_rett)

# ---- (1.1) Select, mutate, rename ------------------------------------------
metadata_rett_clean <- gse_rett %>%
  dplyr::select(1, 2, 10, 11, 12, 14) %>%
  dplyr::rename(tissue    = characteristics_ch1) %>%
  dplyr::rename(age       = characteristics_ch1.1) %>%
  dplyr::rename(timepoint = characteristics_ch1.4) %>%
  dplyr::rename(gene = characteristics_ch1.2) %>%
  dplyr::mutate(tissue    = gsub("tissue: ", "", tissue)) %>%
  dplyr::mutate(timepoint = gsub("timepoint: ", "", timepoint)) %>%
  dplyr::mutate(age       = gsub("age: ", "", age)) %>%
  dplyr::mutate(gene       = gsub("gene: ", "", gene))

# visualize to check that the filtering worked as expected
#View(metadata_rett_clean)

# keep only baseline samples (timepoint == 0) -- excludes on-treatment
metadata_rett_final <- metadata_rett_clean %>%
  dplyr::filter(timepoint == "Timepoint 0") %>%
  dplyr::filter(gene == "genotype: MECP2")

# visualize to check that the filtering worked as expected
#View(metadata_rett_final)

# ---- (1.2) GEO metadata exploration: GSE234297 (Healthy cohort) ----------------------
gse_control <- get_geo_metadata("GSE234297")

# check the real column names before selecting
colnames(gse_control)

metadata_control_clean <- gse_control %>%
  dplyr::select(1, 2, 10, 11) %>%
  dplyr::rename(tissue    = characteristics_ch1) %>%
  dplyr::rename(disease       = characteristics_ch1.1) %>%
  dplyr::mutate(tissue    = gsub("tissue: ", "", tissue)) %>%
  dplyr::mutate(disease = gsub("disease: ", "", disease))

# visualize to check that the filtering worked as expected
#View(metadata_control_clean)

# keep only healthy control samples 
metadata_control_final <- metadata_control_clean %>%
  dplyr::filter(disease == "disease state: Healthy control")

# visualize to check that the filtering worked as expected
#View(metadata_control_final)

# ---- (2) Import raw counts -------------------------------------------------
# raw counts already downloaded above into GSE198856/ and GSE234297/ folders

# 2.1 Participant (folder A) - featureCounts output 
participant_counts <- read_featurecounts(
  here("doutorado", "rna-seq", "A", "counts_corrected.txt")
)
  
# selected GSMs that were filtered from the metadata tables above
selected_gsms_rett    <- metadata_rett_final$geo_accession
selected_gsms_control <- metadata_control_final$geo_accession
 

# 2.2 GSE198856 (RTT cohort) - NCBI matrix (Entrez gene id), keep selected GSMs only
rett_counts_raw <- read_ncbi_raw_counts(
  here("doutorado", "rna-seq","data", "geo_cache", "GSE198856", "GSE198856_raw_counts_GRCh38.p13_NCBI.tsv.gz")
) %>%
  dplyr::select(all_of(selected_gsms_rett))

# map Entrez -> Ensembl so it can be joined with the participant counts later
rett_id_map <- build_entrez_ensembl_map(rownames(rett_counts_raw))
sum(is.na(rett_id_map$ensembl_id))                       
sum(duplicated(na.omit(rett_id_map$ensembl_id)))          

# collapse rows with the same Ensembl ID
rett_counts_raw <- collapse_counts_by_id(rett_counts_raw, rett_id_map$ensembl_id)
#View(rett_counts_raw)

# 2.3 GSE234297 (Healthy cohort) -- same as the RTT cohort above
control_counts_raw <- read_ncbi_raw_counts(
  here("doutorado", "rna-seq","data", "geo_cache", "GSE234297", "GSE234297_raw_counts_GRCh38.p13_NCBI.tsv.gz")
)

# check for any selected GSMs that are missing from the NCBI count matrix
missing_control <- setdiff(selected_gsms_control, colnames(control_counts_raw))
if (length(missing_control) > 0) {
  message("Healthy controls not in the NCBI count matrix (removed): ", paste(missing_control, collapse = ", "))
}
selected_gsms_control <- intersect(selected_gsms_control, colnames(control_counts_raw))

# select only the GSMs that were filtered from the metadata tables above
control_counts_raw <- control_counts_raw %>%
  dplyr::select(all_of(selected_gsms_control))

# map Entrez -> Ensembl so it can be joined with the participant counts later
control_id_map <- build_entrez_ensembl_map(rownames(control_counts_raw))
sum(is.na(control_id_map$ensembl_id))                       
sum(duplicated(na.omit(control_id_map$ensembl_id)))          

# collapse rows with the same Ensembl ID
control_counts_raw <- collapse_counts_by_id(control_counts_raw, control_id_map$ensembl_id)
#View(control_counts_raw)

# 2.4 Merge into a single counts matrix ----------------------------------
participant_counts_wide <- participant_counts %>%
  dplyr::select(Geneid, Participant = count) %>%
  tibble::column_to_rownames("Geneid")

# Find common genes across all three datasets (participant, RTT, Healthy)
common_genes <- Reduce(intersect, list(
  rownames(participant_counts_wide),
  rownames(rett_counts_raw),
  rownames(control_counts_raw)
))

# Create a combined counts matrix with common genes only
counts_matrix <- cbind(
  participant_counts_wide[common_genes, , drop = FALSE],
  rett_counts_raw[common_genes, , drop = FALSE],
  control_counts_raw[common_genes, , drop = FALSE]
) %>% as.matrix()

# visualize the counts matrix to check that the merging worked as expected
#View(counts_matrix)


# ---- (3) Gene length (same GTF used in the STAR/featureCounts alignment) ---
gene_lengths <- get_gene_lengths(
  here("doutorado", "rna-seq",  "data", "genome_Homo_sapiens.GRCh38.111.gtf")
)

# ---- (4-5) TPM + log2(TPM+1) -----------------------------------------------
log2_matrix_panelA <- normalize_tpm_log2(counts_matrix, gene_lengths)
#View(log2_matrix_panelA)

# Save sample-group metadata too -- A6/A6b/A7/A8 
sample_metadata_panelA <- data.frame(
  sample_id = colnames(log2_matrix_panelA),
  group = dplyr::case_when(
    colnames(log2_matrix_panelA) == "Participant"         ~ "p.(Val132Phe)",
    colnames(log2_matrix_panelA) %in% selected_gsms_control ~ "GSE234297",
    colnames(log2_matrix_panelA) %in% selected_gsms_rett     ~ "GSE198856",
    TRUE ~ "Unknown"
  )
)

if (any(sample_metadata_panelA$group == "Unknown")) {
  stop(sum(sample_metadata_panelA$group == "Unknown"), " sample(s) without a group: ",
       paste(head(sample_metadata_panelA$sample_id[sample_metadata_panelA$group == "Unknown"]), collapse = ", "))
}
print(table(sample_metadata_panelA$group))

# Save matrix and metadata for downstream analysis
saveRDS(sample_metadata_panelA, here("doutorado", "rna-seq", "A", "outputs", "tables", "sample_metadata_panelA.rds"))
saveRDS(gene_lengths, here("doutorado", "rna-seq", "A", "outputs", "tables", "gene_lengths.rds")) 
saveRDS(log2_matrix_panelA, here("doutorado", "rna-seq", "A", "outputs", "tables", "log2_matrix_panelA.rds")) 
saveRDS(counts_matrix, here("doutorado", "rna-seq", "A", "outputs", "tables", "counts_matrix_panelA.rds"))

# message to indicate successful completion of the script
message("\n✔ OK, all set — script A1_quantification_tpm_log2.R ran successfully (", format(Sys.time(), "%d/%m/%Y %H:%M"), ")")


