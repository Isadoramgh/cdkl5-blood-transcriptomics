# ========== B1_quantification_tpm_log2.R ==========
# Panel B (Organoids) -- two datasets, each compared only with its own isogenic control, never merged 
#   B-CDD:  GSE319077 -- CDD organoids (A/B) x isogenic controls (D)
#   B-Rett: GSE318601 -- MECP2[V247X] / MECP2[R306C] organoids x isogenic controls
# Output: log2_matrix_panelB_cdd and log2_matrix_panelB_rett (genes x samples)

#libraries necessary for the script
library(here)
library(dplyr)
library(tidyverse)
library(GEOquery)

# Load common functions
source(here("doutorado","rna-seq","scripts", "00_common_functions.R"))

# Create output directories if they don't exist
dir.create(here("doutorado","rna-seq", "B","outputs", "tables"), recursive = TRUE, showWarnings = FALSE)

# ---- DATASET 1: GSE319077 (CDD) ------------------------------------------------

# ---- (1) GEO metadata exploration --------------------------------
gse_cdd <- get_geo_metadata("GSE319077", destdir = here("doutorado", "rna-seq", "B", "GSE319077"))
head(gse_cdd)

# check the real column names before selecting 
colnames(gse_cdd)

# ---- (2) Select, mutate, rename ------------------------------------------
metadata_cdd <- gse_cdd %>%
  dplyr::select(title, geo_accession, description, characteristics_ch1.3) %>%
  dplyr::rename(library_name = description) %>%
  dplyr::mutate(library_name = gsub("Library name: ", "", library_name)) %>%
  dplyr::mutate(line      = sub("_.*", "", title)) %>%
  dplyr::mutate(replicate = sub(".*_(Rep[0-9]+)$", "\\1", title)) %>%
  dplyr::mutate(letter    = sub("^[^_]+_([A-Z])_.*$", "\\1", title)) %>%
  dplyr::mutate(group     = ifelse(grepl("control", characteristics_ch1.3), "Control", "CDD")) %>%
  dplyr::mutate(variant   = ifelse(group == "Control", "control",
                                   sub(".*(p\\.[^ ,)]+).*", "\\1", characteristics_ch1.3))) %>%
  dplyr::mutate(pair_id   = paste(line, replicate, sep = "_")) %>%
  dplyr::select(geo_accession, library_name, line, variant, replicate, letter, group,
                pair_id, characteristics_ch1.3)

# visualize to check that the filtering worked as expected
#View(metadata_cdd)

# ---- (3) Import raw counts -------------------------------------------------
cdd_counts_raw <- read_geo_wide_counts(
  path        = here("doutorado", "rna-seq", "B", "GSE319077", "GSE319077_raw_counts_withAnnotation.tsv"),
  gene_col    = "gene_id",
  sample_cols = metadata_cdd$library_name
)

# rename the library names to GSM accessions
colnames(cdd_counts_raw) <- metadata_cdd$geo_accession[
  match(colnames(cdd_counts_raw), metadata_cdd$library_name)]
stopifnot(!anyNA(colnames(cdd_counts_raw)))
#View(cdd_counts_raw)

# ---- DATASET 2: GSE318601 (Rett) -----------------------------------------------
# Counts come from the Nextflow reprocessing (STAR hg38 + featureCounts)

# ---- (1) GEO metadata exploration --------------------------------
gse_rett <- get_geo_metadata("GSE318601", destdir = here("doutorado", "rna-seq", "B", "GSE318601"))

# check the real column names before selecting 
colnames(gse_rett)

# ---- (2) Select, mutate, rename ------------------------------------------
metadata_rett <- gse_rett %>%
  dplyr::select(title, geo_accession) %>%
  dplyr::rename(sample_id = geo_accession) %>%
  dplyr::mutate(group     = ifelse(grepl("isogenic control", title), "Control", "Rett")) %>%
  dplyr::mutate(mutation  = dplyr::case_when(
    grepl("V247X", title) ~ "V247X",
    grepl("R306C", title) ~ "R306C",
    TRUE ~ NA_character_
  )) %>%
  dplyr::mutate(replicate = sub(".*, (rep[0-9]+)$", "\\1", title))

#View(metadata_rett)
print(table(metadata_rett$mutation, metadata_rett$group))

# ---- (2) Import and merge the 8 per-sample featureCounts files --------------
# Copy results/counts/GSM*_featureCounts_counts.txt from the Nextflow run into the GSE318601/ folder first.
rett_files <- list.files(
  here("doutorado", "rna-seq", "B", "GSE318601"),
  pattern = "featureCounts_counts.txt$",
  full.names = TRUE
)

# the GSM accession is the first underscore-separated token of the file name
rett_gsm_ids <- sub("_.*", "", basename(rett_files))

rett_counts_raw <- read_and_merge_featurecounts(rett_files, sample_names = rett_gsm_ids)


# same column order as the metadata
rett_counts_raw <- rett_counts_raw[, metadata_rett$sample_id, drop = FALSE]
#View(rett_counts_raw)


# ---- (3) Gene length, TPM and log2(TPM+1) -------------------------------

# ---- 3.1 Gene length (same GTF / same lengths used in Panel A) --------------
# Reuse the lengths saved by A1; if they are not there, build them from the GTF.
gene_lengths_panelA <- here("doutorado", "rna-seq", "A", "outputs", "tables", "gene_lengths.rds")

if (file.exists(gene_lengths_panelA)) {
  gene_lengths <- readRDS(gene_lengths_panelA)
} else {
  gene_lengths <- get_gene_lengths(
    here("doutorado", "rna-seq", "data", "genome_Homo_sapiens.GRCh38.111.gtf"),
    cache_path = here("doutorado", "rna-seq", "B", "outputs", "tables", "gene_lengths.rds")
  )
}
saveRDS(gene_lengths, here("doutorado", "rna-seq", "B", "outputs", "tables", "gene_lengths.rds")) 

# ----(4) TPM + log2(TPM+1) -----------------------------------------------
cdd_counts_matrix  <- as.matrix(cdd_counts_raw)
rett_counts_matrix <- as.matrix(rett_counts_raw)

log2_matrix_panelB_cdd  <- normalize_tpm_log2(cdd_counts_matrix,  gene_lengths)
log2_matrix_panelB_rett <- normalize_tpm_log2(rett_counts_matrix, gene_lengths)

# Save matrix and metadata for downstream analysis 
sample_metadata_panelB_cdd  <- as.data.frame(metadata_cdd)
sample_metadata_panelB_rett <- as.data.frame(metadata_rett)

saveRDS(log2_matrix_panelB_cdd,  here("doutorado", "rna-seq", "B", "outputs", "tables", "log2_matrix_panelB_cdd.rds"))
saveRDS(log2_matrix_panelB_rett, here("doutorado", "rna-seq", "B", "outputs", "tables", "log2_matrix_panelB_rett.rds"))
saveRDS(sample_metadata_panelB_cdd,  here("doutorado", "rna-seq", "B", "outputs", "tables", "sample_metadata_panelB_cdd.rds"))
saveRDS(sample_metadata_panelB_rett, here("doutorado", "rna-seq", "B", "outputs", "tables", "sample_metadata_panelB_rett.rds"))

#print(table(sample_metadata_panelB_cdd$group))
#print(table(sample_metadata_panelB_rett$group))

# ---- (5) Quality Control Output --------------------------------------------
message("[B-CDD]  Genes: ", nrow(log2_matrix_panelB_cdd),  " | Samples: ", ncol(log2_matrix_panelB_cdd))
message("[B-Rett] Genes: ", nrow(log2_matrix_panelB_rett), " | Samples: ", ncol(log2_matrix_panelB_rett))

# message to indicate successful completion of the script
message("\n\u2714 OK, all set \u2014 script B1_quantification_tpm_log2.R ran successfully (", format(Sys.time(), "%d/%m/%Y %H:%M"), ")")
