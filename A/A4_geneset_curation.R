# ========== A4_geneset_curation.R ==========
# Restrict the matrix to genes with low length bias because = 3'-DGE sequencing struggles with extreme gene lengths 

# libraries necessary for the script
library(here)
library(msigdbr)

# ---- (1) Load Data ---------------------------------------------------------
# Load the quantile-normalized matrix (validated in A3)
matrix_norm <- readRDS(here("doutorado", "rna-seq", "A","outputs", "tables", "log2_matrix_panelA_quant.rds"))

# Load the gene lengths computed in step A1
gene_lengths <- readRDS(here("doutorado", "rna-seq", "A", "outputs", "tables", "gene_lengths.rds"))

# ---- (2) Align Genes -------------------------------------------------------
common_genes <- intersect(rownames(matrix_norm), names(gene_lengths))
lengths_filtered <- gene_lengths[common_genes]

# ---- (3) Calculate Length Boundaries ---------------------------------------
# Determine the 10th and 90th percentiles to establish "typical" gene lengths
lower_bound <- quantile(lengths_filtered, probs = 0.1)
upper_bound <- quantile(lengths_filtered, probs = 0.9)

# ---- (4) Filter the Matrix -------------------------------------------------
# Select only the Ensembl IDs that fall strictly inside the safe length window
safe_genes <- names(lengths_filtered)[
  lengths_filtered > lower_bound & lengths_filtered < upper_bound
]

# Subset the normalized matrix to keep only these safe genes
matrix_curated <- matrix_norm[safe_genes, , drop = FALSE]

# ---- (5) Save the Curated Matrix -------------------------------------------
saveRDS(matrix_curated, here("doutorado", "rna-seq", "A", "outputs", "tables", "log2_matrix_panelA_curated.rds"))

# ---- (6) Quality Control Output --------------------------------------------
message(paste("Original gene count:", nrow(matrix_norm)))
message(paste("Curated gene count:", nrow(matrix_curated)))

# ---- (7) Biological gene set curation ---------------------------------------
# build the final list of gene sets used by GSVA (A5)

# 7.1 Hallmark -- 
hallmark_df <- msigdbr(species = "Homo sapiens", collection = "H")
 
# 7.2 KEGG, Reactome, GO:BP 
kegg_df     <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:KEGG_MEDICUS")
reactome_df <- msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:REACTOME")
gobp_df     <- msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")

# 7.3 Combine Hallmark
pathway_df <- dplyr::bind_rows(kegg_df, reactome_df, gobp_df) 
 
# 7.4 combine all gene sets
curated_msigdb_df <- dplyr::bind_rows(hallmark_df, pathway_df)
 
# 7.5 Build the named list GSVA expects, restricted to genes that were curated
gene_sets_curated <- split(curated_msigdb_df$ensembl_gene, curated_msigdb_df$gs_name)
gene_sets_curated <- lapply(gene_sets_curated, function(genes) intersect(genes, rownames(matrix_curated)))
gene_sets_curated <- gene_sets_curated[lengths(gene_sets_curated) > 0]
 
# Save the curated gene sets
saveRDS(gene_sets_curated, here("doutorado", "rna-seq", "A", "outputs", "tables", "gene_sets_curated_panelA.rds"))
 

# ---- (8) Quality Control Output --------------------------------------------
message(paste("Hallmark gene sets:", length(unique(hallmark_df$gs_name))))
message(paste("KEGG/Reactome/GO:BP gene sets:", length(unique(pathway_df$gs_name))))
message(paste("Total curated gene sets:", length(gene_sets_curated)))

# message to indicate successful completion of the script
message("\n✔ OK, all set — script A4_geneset_curation.R ran successfully (", format(Sys.time(), "%d/%m/%Y %H:%M"), ")")