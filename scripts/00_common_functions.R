# ========== 00_common_functions.R ==========
# Objective: reusable functions shared by Panel A (blood) and Panel B
# (organoid/neuron) scripts -- GEO metadata lookup, raw counts import,
# gene-length calculation from a GTF, TPM, and log2(TPM+1) transformation.
# Also the heatmap helpers shared by A9, B7 and C2.
# Sourced by A1, A9 and B1, never run on its own.

library(here)
library(dplyr)
library(GEOquery)
library(GenomicFeatures)
library(rtracklayer)
library(org.Hs.eg.db)

# ---- 1. Metadata exploration -------------------------------------------
# Pulls the full sample metadata table for a GEO series (age, sex, tissue,
# group, platform, etc.), so you can inspect it before deciding which GSMs
# to keep.
get_geo_metadata <- function(gse_id, destdir = here("data", "geo_cache")) {
  dir.create(destdir, recursive = TRUE, showWarnings = FALSE)
  gse <- getGEO(gse_id, destdir = destdir, GSEMatrix = TRUE)[[1]]
  pData(gse)
}

# ---- 2. Reading raw counts ----------------------------------------------
# 2a. Your own featureCounts output (has a comment line + a Length column)
read_featurecounts <- function(path) {
  df <- read.table(path, header = TRUE, sep = "\t", skip = 1,
                    stringsAsFactors = FALSE, check.names = FALSE)
  n <- ncol(df)
  colnames(df)[n] <- "count"
  df %>% dplyr::select(Geneid, Length, count)
}

# 2b. Generic reader for supplementary raw-count files downloaded from GEO
# (column names vary by study, so you pass them in).
read_geo_counts <- function(path, gene_col, count_col, sep = "\t") {
  df <- read.table(path, header = TRUE, sep = sep,
                    stringsAsFactors = FALSE, check.names = FALSE)
  df %>%
    dplyr::transmute(Geneid = .data[[gene_col]], count = .data[[count_col]])
}

# 2c. Read the NCBI raw-counts matrix (GeneID = NCBI/Entrez ID, one column
# per GSM). Tab-delimited, first row = header with GSM accessions.
read_ncbi_raw_counts <- function(path) {
  read.table(path, header = TRUE, sep = "\t", row.names = 1,
             check.names = FALSE, stringsAsFactors = FALSE)
}

# 2d. Map NCBI/Entrez Gene IDs (used by the NCBI matrix) to Ensembl gene IDs
# (used by your featureCounts/GTF), so both sources can be joined by the
# same key. Requires org.Hs.eg.db (Bioconductor).
map_entrez_to_ensembl <- function(entrez_ids) {
  AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db,
    keys      = as.character(entrez_ids),
    column    = "ENSEMBL",
    keytype   = "ENTREZID",
    multiVals = "first"
  )
}

# 2e. Build an inspectable Entrez -> Ensembl mapping table (so you can check
# it -- how many NAs, how many duplicates -- before touching the counts).
build_entrez_ensembl_map <- function(entrez_ids) {
  ensembl_ids <- map_entrez_to_ensembl(entrez_ids)
  data.frame(
    entrez_id  = names(ensembl_ids),
    ensembl_id = unname(ensembl_ids),
    row.names  = NULL
  )
}

# 2f. Collapse a raw-counts data frame onto a new set of gene IDs (e.g. after
# mapping Entrez -> Ensembl), summing counts for any rows that land on the
# same target ID -- this happens because some distinct Entrez IDs map to the
# same Ensembl gene (pseudoautosomal genes, historical duplicate records,
# etc.). Rows where new_ids is NA (no mapping found) are dropped. Summing,
# not picking one row arbitrarily, is the correct way to collapse counts,
# since read counts are additive.
collapse_counts_by_id <- function(counts_df, new_ids) {
  counts_df$new_gene_id <- new_ids
  counts_df <- counts_df[!is.na(counts_df$new_gene_id), ]
  collapsed <- stats::aggregate(
    . ~ new_gene_id,
    data = counts_df,
    FUN  = sum
  )
  rownames(collapsed) <- collapsed$new_gene_id
  collapsed$new_gene_id <- NULL
  collapsed
}

# 2g. Read a wide GEO counts matrix that has extra annotation columns mixed
# in with the sample count columns (e.g. a "raw_counts_withAnnotation" file
# -- GeneID, Symbol, Biotype, ..., GSM1, GSM2, ...). Set the gene ID column
# as row names and drop everything that is not one of the requested sample
# columns.
read_geo_wide_counts <- function(path, gene_col, sample_cols, sep = "\t") {
  df <- read.table(path, header = TRUE, sep = sep,
                    stringsAsFactors = FALSE, check.names = FALSE)
  rownames(df) <- df[[gene_col]]
  df[, sample_cols, drop = FALSE]
}

# 2h. Read and merge several per-sample featureCounts files (same layout as
# read_featurecounts()) into one counts matrix. Genes are matched by Geneid;
# any gene missing in one file becomes NA there (rare, but worth checking).
read_and_merge_featurecounts <- function(file_paths, sample_names = NULL) {
  if (is.null(sample_names)) sample_names <- names(file_paths)
  if (is.null(sample_names)) sample_names <- basename(file_paths)

  counts_list <- Map(function(path, name) {
    df <- read_featurecounts(path)
    df %>% dplyr::select(Geneid, !!name := count)
  }, file_paths, sample_names)

  merged <- Reduce(function(x, y) dplyr::full_join(x, y, by = "Geneid"), counts_list)
  merged %>% tibble::column_to_rownames("Geneid")
}

# 2i. Map gene SYMBOLs (used by RefSeq/UCSC-annotated featureCounts, like
# GSE318601) to Ensembl gene IDs. Same logic as map_entrez_to_ensembl(), but
# keytype = "SYMBOL".
map_symbol_to_ensembl <- function(symbols) {
  AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db,
    keys      = as.character(symbols),
    column    = "ENSEMBL",
    keytype   = "SYMBOL",
    multiVals = "first"
  )
}

# 2j. Inspectable Symbol -> Ensembl mapping table (same idea as
# build_entrez_ensembl_map(), for the GSE318601 symbol-based counts).
build_symbol_ensembl_map <- function(symbols) {
  ensembl_ids <- map_symbol_to_ensembl(symbols)
  data.frame(
    symbol     = names(ensembl_ids),
    ensembl_id = unname(ensembl_ids),
    row.names  = NULL
  )
}

# ---- 3. Gene length (needed for TPM) -------------------------------------
# Computed once from the GTF via GenomicFeatures (merged, non-overlapping
# exon length per gene) and reused for EVERY sample/source -- patient, GEO
# control, GEO Rett -- so all TPMs share the same length definition.
# Slow the first time (builds a TxDb); cache the result to .rds.
get_gene_lengths <- function(gtf_path, cache_path = here("data", "gene_lengths.rds")) {
  if (file.exists(cache_path)) return(readRDS(cache_path))

  txdb <- txdbmaker::makeTxDbFromGFF(gtf_path, format = "gtf")
  exons_by_gene <- GenomicFeatures::exonsBy(txdb, by = "gene")
  reduced_exons <- IRanges::reduce(exons_by_gene)
  lengths <- sum(BiocGenerics::width(reduced_exons))

  saveRDS(lengths, cache_path)
  lengths
}

# ---- 4. TPM -----------------------------------------------------------
# counts_matrix: genes (rows) x samples (columns), raw counts
# gene_lengths : named numeric vector, length in bp, names = Geneid
calculate_tpm <- function(counts_matrix, gene_lengths) {
  common_genes <- intersect(rownames(counts_matrix), names(gene_lengths))
  counts_matrix <- counts_matrix[common_genes, , drop = FALSE]
  lengths_kb <- gene_lengths[common_genes] / 1000

  rpk <- sweep(counts_matrix, 1, lengths_kb, FUN = "/")
  scaling_factors <- colSums(rpk) / 1e6
  tpm <- sweep(rpk, 2, scaling_factors, FUN = "/")
  tpm
}

# ---- 5. log2(TPM + 1) ---------------------------------------------------
log2_transform <- function(tpm_matrix) {
  log2(tpm_matrix + 1)
}

# ---- 6. Wrapper: raw counts -> TPM -> log2 -------------------------------
normalize_tpm_log2 <- function(counts_matrix, gene_lengths) {
  tpm <- calculate_tpm(counts_matrix, gene_lengths)
  log2_transform(tpm)
}

# ---- 7. Heatmap helpers (same style in A9, B7 and C2) --------------------
# 7a. Clean pathway names for the row labels
clean_labels <- function(x) {
  x %>%
    gsub("^HALLMARK_|^KEGG_MEDICUS_|^KEGG_|^REACTOME_|^GOBP_|^GOCC_|^GOMF_|^WP_", "", .) %>%
    gsub("_", " ", .)
}

# 7b. Group brackets under the heatmap columns. One label per group; groups
# with more than one column get a bracket. Column positions follow pheatmap's
# layout: equal cell width, 4 bigpts per gap.
add_group_brackets <- function(hm, group_names, group_sizes, gaps = integer(0)) {
  n_col    <- sum(group_sizes)
  gap_unit <- grid::unit(4, "bigpts")
  cell_w   <- (grid::unit(1, "npc") - length(gaps) * gap_unit) * (1 / n_col)
  x_left   <- function(j) (j - 1) * cell_w + sum(j > gaps) * gap_unit
  x_right  <- function(j) j * cell_w + sum(j > gaps) * gap_unit

  y_top <- grid::unit(1, "npc") - grid::unit(0.3, "lines")
  y_bar <- grid::unit(1, "npc") - grid::unit(0.9, "lines")
  y_lab <- grid::unit(1, "npc") - grid::unit(1.9, "lines")
  pad   <- grid::unit(1, "mm")

  ends   <- cumsum(group_sizes)
  starts <- ends - group_sizes + 1
  grobs <- lapply(seq_along(group_names), function(k) {
    xl <- x_left(starts[k]); xr <- x_right(ends[k])
    lab <- grid::textGrob(group_names[k], x = (xl + xr) * 0.5, y = y_lab,
                          gp = grid::gpar(fontsize = 11))
    if (group_sizes[k] == 1) return(lab)
    grid::gTree(children = grid::gList(
      grid::segmentsGrob(x0 = grid::unit.c(xl + pad, xl + pad, xr - pad),
                         x1 = grid::unit.c(xr - pad, xl + pad, xr - pad),
                         y0 = grid::unit.c(y_bar, y_bar, y_bar),
                         y1 = grid::unit.c(y_bar, y_top, y_top),
                         gp = grid::gpar(lwd = 1.2)),
      lab))
  })

  gt      <- hm$gtable
  mat_pos <- gt$layout[gt$layout$name == "matrix", ]
  cn_pos  <- gt$layout[gt$layout$name == "col_names", ]
  row_after <- if (nrow(cn_pos) > 0) cn_pos$t else mat_pos$t

  gt$heights[mat_pos$t] <- gt$heights[mat_pos$t] - grid::unit(3.6, "lines")   # room for the new row
  gt <- gtable::gtable_add_rows(gt, grid::unit(3.6, "lines"), pos = row_after)
  gtable::gtable_add_grob(gt, grid::gTree(children = do.call(grid::gList, grobs)),
                          t = row_after + 1, l = mat_pos$l, clip = "off", name = "col_brackets")
}

# 7c. Save a heatmap gtable as PNG
save_heatmap <- function(gt, file, width, height = 3300) {
  png(file, width = width, height = height, res = 300)
  grid::grid.newpage()
  grid::grid.draw(gt)
  dev.off()
}