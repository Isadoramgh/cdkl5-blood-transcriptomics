# ========== B2_geneset_curation.R ==========
#maintain the length because of Panel A 
# Output: gene_sets_curated_panelB.rds

#libraries necessary for the script
library(here)
library(msigdbr)

# ---- (1) Load Data ---------------------------------------------------------
# log2(TPM+1) matrices and gene lengths saved by B1
log2_matrix_panelB_cdd  <- readRDS(here("doutorado", "rna-seq", "B", "outputs", "tables", "log2_matrix_panelB_cdd.rds"))
log2_matrix_panelB_rett <- readRDS(here("doutorado", "rna-seq", "B", "outputs", "tables", "log2_matrix_panelB_rett.rds"))
gene_lengths            <- readRDS(here("doutorado", "rna-seq", "B", "outputs", "tables", "gene_lengths.rds"))

# ---- (2) Align Genes -------------------------------------------------------
# One common gene universe for both sub-panels, so the length window is the
# same for B-CDD and B-Rett (and the gene sets are comparable between them).
common_genes     <- Reduce(intersect, list(rownames(log2_matrix_panelB_cdd),
                                           rownames(log2_matrix_panelB_rett),
                                           names(gene_lengths)))
lengths_filtered <- gene_lengths[common_genes]

# ---- (3) Calculate Length Boundaries ---------------------------------------
# 10th and 90th percentiles = "typical" gene lengths (same rule as A4)
lower_bound <- quantile(lengths_filtered, probs = 0.1)
upper_bound <- quantile(lengths_filtered, probs = 0.9)

# ---- (4) Filter the Matrices -----------------------------------------------
safe_genes <- names(lengths_filtered)[
  lengths_filtered > lower_bound & lengths_filtered < upper_bound
]

matrix_curated_cdd  <- log2_matrix_panelB_cdd[safe_genes, , drop = FALSE]
matrix_curated_rett <- log2_matrix_panelB_rett[safe_genes, , drop = FALSE]

# ---- (5) Save the Curated Matrices -----------------------------------------
saveRDS(matrix_curated_cdd,  here("doutorado", "rna-seq", "B", "outputs", "tables", "log2_matrix_panelB_cdd_curated.rds"))
saveRDS(matrix_curated_rett, here("doutorado", "rna-seq", "B", "outputs", "tables", "log2_matrix_panelB_rett_curated.rds"))

# ---- (6) Quality Control Output: genes --------------------------------------------
message(paste("Genes in common (B-CDD, B-Rett, GTF):", length(common_genes)))
message(paste("Curated gene count (both sub-panels):", length(safe_genes)))

# ---- (7) Biological gene set curation ---------------------------------------
# Same gene sets as A4 (Hallmark all 50 + KEGG Medicus + Reactome + GO:BP).

# 7a. Hallmark
hallmark_df <- msigdbr(species = "Homo sapiens", collection = "H")

# 7b. KEGG, Reactome, GO:BP
kegg_df     <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:KEGG_MEDICUS")
reactome_df <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:REACTOME")
gobp_df     <- msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")

pathway_df <- dplyr::bind_rows(kegg_df, reactome_df, gobp_df)

# 7c. Combine Hallmark + pathways into one gene set table
curated_msigdb_df <- dplyr::bind_rows(hallmark_df, pathway_df)

# 7d. Build the named list GSVA expects, restricted to the curated genes
# (the curated gene universe is the same in B-CDD and B-Rett)
gene_sets_curated_panelB <- split(curated_msigdb_df$ensembl_gene, curated_msigdb_df$gs_name)
gene_sets_curated_panelB <- lapply(gene_sets_curated_panelB, function(genes) intersect(genes, safe_genes))
gene_sets_curated_panelB <- gene_sets_curated_panelB[lengths(gene_sets_curated_panelB) > 0]

saveRDS(gene_sets_curated_panelB, here("doutorado", "rna-seq", "B", "outputs", "tables", "gene_sets_curated_panelB.rds"))

# ---- (8) Quality Control Output: genes sets --------------------------------------------
message(paste("Hallmark gene sets:", length(unique(hallmark_df$gs_name))))
message(paste("KEGG/Reactome/GO:BP gene sets:", length(unique(pathway_df$gs_name))))
message(paste("Total curated gene sets:", length(gene_sets_curated_panelB)))

# message to indicate successful completion of the script
message("\n✔ OK, all set — script B2_geneset_curation.R ran successfully (", format(Sys.time(), "%d/%m/%Y %H:%M"), ")")
