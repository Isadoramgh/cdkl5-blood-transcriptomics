# ========== C3_pathway_network.R ==========
# pathway network(like Cytoscape)

# librarys necessary for the script
library(here)
library(dplyr)
library(igraph)
library(ggplot2)
library(ggforce)
library(ggrepel)
library(stringr)
library(org.Hs.eg.db)

# Create output directories if they don't exist
dir.create(here("doutorado", "rna-seq", "C", "outputs", "plots"),  recursive = TRUE, showWarnings = FALSE)
dir.create(here("doutorado", "rna-seq", "C", "outputs", "tables"), recursive = TRUE, showWarnings = FALSE)

num_nodes       <- 150    # maximum pathways considered
sim_cutoff      <- 0.25   # minimum combined similarity to draw an edge
min_cluster     <- 3      # clusters with fewer pathways are left out of the figure

set.seed(42)             

# ---- (1) Load the C1 table and the gene sets ---------------------------------
dat      <- readRDS(here("doutorado", "rna-seq", "C", "outputs", "tables", "concordance_panelAB.rds"))
tab      <- dat$table
cdd_cols <- dat$cdd_cols

gene_sets <- readRDS(here("doutorado", "rna-seq", "B", "outputs", "tables", "gene_sets_curated_panelB.rds"))

clean_label <- function(x) {
  x %>%
    gsub("^HALLMARK_|^KEGG_MEDICUS_|^KEGG_|^REACTOME_|^GOBP_|^GOCC_|^GOMF_|^WP_", "", .) %>%
    gsub("_", " ", .)
}

# ---- (2) Nodes: pathways that agree between the patient and the CDD organoids
nodes <- tab %>%
  dplyr::filter(Pathway %in% names(gene_sets)) %>%
  dplyr::arrange(dplyr::desc(abs(Z_Patient_A))) %>%      # same ranking as C2
  head(num_nodes) %>%
  dplyr::mutate(
    n_genes        = lengths(gene_sets[Pathway]),
    label_txt      = str_wrap(clean_label(Pathway), width = 28),
    Concordant_CDD = Class %in% c("CDD_core", "CDD_partial")   # agrees with >= 1 CDD organoid
  ) %>%
  dplyr::select(name = Pathway, Class, Support, Concordant_CDD, Shared_With_Rett,
                Z_Patient_A, n_genes, label_txt)

# ---- (3) Edges: similarity between gene sets ---------------------------------
# combined coefficient (EnrichmentMap): 0.5 * Jaccard + 0.5 * overlap coefficient
pairs <- t(combn(nodes$name, 2))
edges <- data.frame(from = pairs[, 1], to = pairs[, 2], stringsAsFactors = FALSE)
edges$similarity <- mapply(function(a, b) {
  ga <- gene_sets[[a]]; gb <- gene_sets[[b]]
  n_int <- length(intersect(ga, gb))
  0.5 * n_int / length(union(ga, gb)) + 0.5 * n_int / min(length(ga), length(gb))
}, edges$from, edges$to)
edges <- edges[edges$similarity >= sim_cutoff, ]

# keep in the figure only the pathways linked to at least one other
nodes_all <- nodes
nodes     <- nodes[nodes$name %in% c(edges$from, edges$to), ]

# ---- (4) Clusters, graph and layout (shared by both figures) ----------------
# clusters of tightly linked pathways (Louvain); a cluster is named after its pathway
# with the largest |Z| in the patient (AutoAnnotate-like)
g_all <- graph_from_data_frame(edges, directed = FALSE, vertices = nodes)
nodes$Cluster <- as.integer(membership(cluster_louvain(g_all, weights = E(g_all)$similarity))[nodes$name])

cluster_info <- nodes %>%
  dplyr::group_by(Cluster) %>%
  dplyr::summarise(Cluster_Size  = dplyr::n(),
                   Cluster_Label = label_txt[which.max(abs(Z_Patient_A))], .groups = "drop")

nodes <- nodes %>%
  dplyr::left_join(cluster_info, by = "Cluster") %>%
  dplyr::mutate(cluster_label = Cluster_Label)

nodes_linked <- nodes   # every linked pathway, with its cluster (kept for the table)

# keep only the clusters with >= min_cluster pathways: small isolated pairs add clutter
nodes <- nodes[nodes$Cluster_Size >= min_cluster, ]
edges <- edges[edges$from %in% nodes$name & edges$to %in% nodes$name, ]

g   <- graph_from_data_frame(edges, directed = FALSE, vertices = nodes)
lay <- layout_with_fr(g, weights = E(g)$similarity, niter = 2000)

nodes$x <- lay[, 1]
nodes$y <- lay[, 2]

# every pathway gets its name
nodes$label_show <- nodes$label_txt

# edge coordinates
edges_xy <- edges %>%
  dplyr::mutate(x    = nodes$x[match(from, nodes$name)], y    = nodes$y[match(from, nodes$name)],
                xend = nodes$x[match(to,   nodes$name)], yend = nodes$y[match(to,   nodes$name)])

# ---- (5) Plot function -------------------------------------------------------
plot_network <- function(fill_var, fill_title, file_stub, cap = NULL,
                         width = 25, height = 20) {

  if (is.null(cap)) cap <- ceiling(max(abs(nodes[[fill_var]]), na.rm = TRUE))

  node_size <- 8
   y_off <- 0.025 * diff(range(nodes$y)) 

   cl_anchor <- nodes %>%
    dplyr::filter(!is.na(cluster_label)) %>%
    dplyr::group_by(Cluster) %>%
    dplyr::slice_max(y, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(y = y + y_off)

  # one label table: node names + cluster names, so ggrepel separates ALL of them
  lab_df <- dplyr::bind_rows(
    nodes %>%
      dplyr::transmute(x, y, label = label_show, face = "plain", txt_size = 4.4,
                       seg_col = "grey60", seg_size = 0.3, pt_size = node_size),
    cl_anchor %>%
      dplyr::transmute(x, y, label = cluster_label, face = "bold", txt_size = 4.8,
                       seg_col = "grey25", seg_size = 0.7, pt_size = 0)   # line goes to the hull edge
  )

  p <- ggplot() +
    geom_mark_hull(data = dplyr::filter(nodes, !is.na(cluster_label)),
                   aes(x = x, y = y, group = Cluster),      # hull only, name drawn below
                   fill = "grey90", colour = "grey60", alpha = 0.45,
                   concavity = 10, expand = unit(4, "mm"), radius = unit(4, "mm"),
                   show.legend = FALSE) +
    geom_segment(data = edges_xy, aes(x = x, y = y, xend = xend, yend = yend, linewidth = similarity),
                 colour = "grey78", alpha = 0.5) +
    scale_linewidth(range = c(0.3, 2.2), name = "Gene overlap") +
    geom_point(data = nodes,
               aes(x = x, y = y, fill = .data[[fill_var]], shape = Shared_With_Rett),
               size = node_size, colour = "grey20", stroke = 0.7) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                         limits = c(-cap, cap), oob = scales::squish, name = fill_title,
                         breaks = scales::breaks_pretty(n = 5)) +
    scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 22),
                       labels = c(`FALSE` = "Circle: Not shared with RTT variants",
                                  `TRUE`  = "Square: Shared with RTT variants"),
                       name = "Shared with") +
    geom_text_repel(data = lab_df,
                    aes(x = x, y = y, label = label, fontface = face, size = txt_size,
                        segment.colour = seg_col),
                    point.size = node_size,                # labels keep clear of the nodes
                    lineheight = 0.9, max.overlaps = Inf,
                    box.padding = 0.5, point.padding = 0.3, force = 3, force_pull = 0.6,
                    min.segment.length = 0, segment.size = 0.4,
                    bg.color = "white", bg.r = 0.15,
                    max.time = 5, max.iter = 50000, seed = 42) +
    scale_size_identity() +
    scale_colour_identity(aesthetics = "segment.colour") +
    scale_x_continuous(expand = expansion(mult = 0.08)) +   # room for labels at the edges
    scale_y_continuous(expand = expansion(mult = 0.06)) +
    guides(fill  = guide_colourbar(order = 1, barheight = unit(60, "mm"), barwidth = unit(7, "mm")),
           shape = guide_legend(order = 2, override.aes = list(size = 7, fill = "white")),
           linewidth = guide_legend(order = 3)) +
    theme_void(base_size = 16) +
    theme(legend.title = element_text(size = 17, face = "bold"),
          legend.text  = element_text(size = 15),
          legend.key.size = unit(10, "mm"),
          legend.spacing.y = unit(8, "mm"),
          plot.margin = margin(10, 10, 10, 10, "mm"))

  out <- here("doutorado", "rna-seq", "C", "outputs", "plots", file_stub)
  ggsave(paste0(out, ".png"), p, width = width, height = height, dpi = 300, bg = "white")
  ggsave(paste0(out, ".pdf"), p, width = width, height = height)
  invisible(p)
}

plot_network("Z_Patient_A", "p.(Val132Phe)\npathway Z-score",
             "C3_Network_ColouredByPatientZ")

# ---- (6) Tables for Cytoscape (File > Import > Network from File) -------------
nodes_out <- nodes_all %>%
  dplyr::mutate(In_Network = name %in% nodes$name) %>%
  dplyr::left_join(dplyr::select(nodes_linked, name, Cluster, Cluster_Size, Cluster_Label), by = "name")
write.csv(nodes_out, here("doutorado", "rna-seq", "C", "outputs", "tables", "C3_Network_Nodes.csv"), row.names = FALSE)
write.csv(edges, here("doutorado", "rna-seq", "C", "outputs", "tables", "C3_Network_Edges.csv"), row.names = FALSE)



# ---- (7) Genes of the network pathways (same table as the old C4, all genes) ----
expr_cut  <- 1
mad_floor <- 0.25
dir_A <- here("doutorado", "rna-seq", "A", "outputs", "tables")
dir_B <- here("doutorado", "rna-seq", "B", "outputs", "tables")

# Panel A: participant and Rett cohort vs healthy controls
mat_A  <- readRDS(file.path(dir_A, "log2_matrix_panelA_curated.rds"))
meta_A <- readRDS(file.path(dir_A, "sample_metadata_panelA.rds"))
patient_id  <- meta_A$sample_id[meta_A$group == "p.(Val132Phe)"]
control_ids <- intersect(colnames(mat_A), meta_A$sample_id[meta_A$group == "GSE234297"])
rett_ids    <- intersect(colnames(mat_A), meta_A$sample_id[meta_A$group == "GSE198856"])

ctrl_med_A <- apply(mat_A[, control_ids], 1, median)
ctrl_mad_A <- pmax(apply(mat_A[, control_ids], 1, mad), mad_floor)
patient_expr  <- mat_A[, patient_id]
z_patient     <- (patient_expr - ctrl_med_A) / ctrl_mad_A
z_rett_cohort <- rowMeans((mat_A[, rett_ids, drop = FALSE] - ctrl_med_A) / ctrl_mad_A)
z_patient[ctrl_med_A < expr_cut] <- NA
z_rett_cohort[ctrl_med_A < expr_cut] <- NA

# Panel B: each variant vs the isogenic controls of its own family
z_panelB <- function(mat, meta) {
  meta    <- meta[match(colnames(mat), meta$sample_id), ]
  strata  <- unique(meta$stratum)
  centers <- sapply(strata, function(s)
    apply(mat[, meta$is_control & meta$stratum == s, drop = FALSE], 1, median))
  resid <- do.call(cbind, lapply(strata, function(s) {
    idx <- which(meta$is_control & meta$stratum == s); n <- length(idx)
    (mat[, idx, drop = FALSE] - centers[, s]) * sqrt(n / (n - 1))
  }))
  z  <- (mat - centers[, meta$stratum]) / pmax(apply(resid, 1, mad), mad_floor)
  vs <- unique(meta$variant[!meta$is_control])
  zv <- sapply(vs, function(v) rowMeans(z[, meta$variant == v, drop = FALSE]))
  zv[apply(mat[, meta$is_control, drop = FALSE], 1, median) < expr_cut, ] <- NA
  zv
}
z_cdd <- z_panelB(readRDS(file.path(dir_B, "log2_matrix_panelB_cdd_curated.rds")),
                  readRDS(file.path(dir_B, "sample_metadata_panelB_cdd.rds")) %>%
                    dplyr::rename(sample_id = geo_accession) %>%
                    dplyr::mutate(stratum = line, is_control = group == "Control"))
z_rtt <- z_panelB(readRDS(file.path(dir_B, "log2_matrix_panelB_rett_curated.rds")),
                  readRDS(file.path(dir_B, "sample_metadata_panelB_rett.rds")) %>%
                    dplyr::mutate(variant = ifelse(group == "Control", "control", mutation),
                                  stratum = mutation, is_control = group == "Control"))
colnames(z_cdd) <- paste0("Z_CDD_Org_", colnames(z_cdd))
colnames(z_rtt) <- paste0("Z_RTT_Org_", colnames(z_rtt))

# genes of the pathways drawn in the network
pw_gene <- dplyr::bind_rows(lapply(nodes$name, function(p)
  data.frame(Pathway = p, Gene = gene_sets[[p]], stringsAsFactors = FALSE)))
genes <- intersect(unique(pw_gene$Gene), intersect(names(z_patient), rownames(z_cdd)))
path_by_gene <- split(clean_label(pw_gene$Pathway), pw_gene$Gene)

gene_tab <- data.frame(
  Gene                = genes,
  Symbol              = mapIds(org.Hs.eg.db, keys = genes, column = "SYMBOL",
                               keytype = "ENSEMBL", multiVals = "first"),
  N_Pathways          = lengths(path_by_gene[genes]),
  Patient_log2TPM_A   = patient_expr[genes],
  Expressed_Patient_A = patient_expr[genes] >= expr_cut,
  Z_Patient_A         = z_patient[genes],
  Z_RTT_Cohort_A      = z_rett_cohort[genes],
  z_cdd[genes, , drop = FALSE],
  z_rtt[match(genes, rownames(z_rtt)), , drop = FALSE],
  Pathways            = vapply(genes, function(g) paste(path_by_gene[[g]], collapse = "; "), ""),
  check.names = FALSE, stringsAsFactors = FALSE)
gene_tab$Symbol[is.na(gene_tab$Symbol)] <- gene_tab$Gene[is.na(gene_tab$Symbol)]

num_cols <- grep("^Z_|log2TPM", names(gene_tab), value = TRUE)
gene_tab[, num_cols] <- round(gene_tab[, num_cols], 3)
gene_tab <- gene_tab[order(-gene_tab$N_Pathways, -abs(ifelse(is.na(gene_tab$Z_Patient_A), 0, gene_tab$Z_Patient_A))), ]

write.csv(gene_tab, here("doutorado", "rna-seq", "C", "outputs", "tables", "C3_Network_Genes.csv"),
          row.names = FALSE)

# ---- (8) Quality Control Output --------------------------------------------
message("Pathways considered: ", nrow(nodes_all), " | linked: ", nrow(nodes_linked), " | in the figure (clusters >= ", min_cluster, "): ", vcount(g))
message("Network: ", vcount(g), " pathways, ", ecount(g), " edges, ",
        sum(cluster_info$Cluster_Size >= min_cluster), " labelled clusters")

# message to indicate successful completion of the script
message("✔ OK, all set — script C3_pathway_network.R ran successfully (", format(Sys.time(), "%d/%m/%Y %H:%M"), ")")