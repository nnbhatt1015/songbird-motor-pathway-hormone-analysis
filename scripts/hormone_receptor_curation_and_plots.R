library(Seurat)
library(qs2)
library(dplyr)
library(ggplot2)
library(ComplexHeatmap)
library(circlize)

graphics.off()

# Load lab paths from config.R
source("config.R")
out_dir <- file.path(out_root, "motor-pathway_female_multiome_seurat_cellbender.0.01_preprocess_cr")
out_fname <- file.path(out_dir, "obj_clustered.qs2")
stopifnot(file.exists(out_fname))

# Create output folders for plots
fig_dir <- file.path(out_dir, "figures_AR_ER")
hm_dir  <- file.path(out_dir, "figures_heatmaps")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(hm_dir,  recursive = TRUE, showWarnings = FALSE)

# Load the final clustered Seurat object
obj <- qs_read(out_fname)
DefaultAssay(obj) <- "SCT"

# Lock in the multiome UMAP and numbered cluster column
reduction_cur <- "umap_weighted_rna30_atac40_mindist0.3nn30"
clus <- "cluster_wknn_rna30_atac40_1"
stopifnot(reduction_cur %in% Reductions(obj), clus %in% colnames(obj@meta.data))

# Prefix cluster numbers with "C" (C1..C23) so Seurat doesn't mangle numeric names
obj$clus_id <- paste0("C", obj[[clus]][, 1])
Idents(obj) <- "clus_id"

# Define gene lists and verify they exist in the SCT assay
hormones_wanted <- c("AR", "CYP19A1", "ESR1", "ESR2")
genes <- intersect(hormones_wanted, rownames(obj))
message("Missing hormone genes: ", paste(setdiff(hormones_wanted, genes), collapse = ", "))

broad_markers <- c("SLC17A6", "GAD1", "SLC1A2", "MBP", "PLP1", "PDGFRA", "CSF1R",
                   "SPEF2", "RGS5", "SOX4", "SOX2", "NECTIN3", "EOMES")
broad_markers <- intersect(broad_markers, rownames(obj))

# Helper functions for ComplexHeatmap
save_ht <- function(ht, file, w, h) {
  pdf(file.path(hm_dir, file), width = w, height = h)
  draw(ht)
  dev.off()
}

avg_scaled <- function(o, feats, group) {
  feats <- intersect(feats, rownames(o))
  a <- AverageExpression(o, features = feats, group.by = group, assay = "SCT")$SCT
  m <- t(scale(t(as.matrix(a))))
  m[is.na(m)] <- 0
  m
}

cols_expr <- colorRamp2(c(-2, 0, 2), c("navy", "white", "firebrick"))

# 1. Raw numbered clusters UMAP
p_raw_umap <- DimPlot(obj, group.by = "clus_id", reduction = reduction_cur,
                      label = TRUE, repel = TRUE) +
  coord_equal() +
  ggtitle("Raw Numbered Clusters (C1-C23)")
print(p_raw_umap)
print(table(obj$clus_id))

# 2. snRNA purity table (top 2 reference matches per cluster)
evidence <- obj@meta.data %>%
  count(cluster_id = clus_id, cluster_snrna) %>%
  group_by(cluster_id) %>%
  mutate(n_cells = sum(n), purity = round(n / n_cells, 2)) %>%
  slice_max(n, n = 2, with_ties = FALSE) %>%
  ungroup()
print(evidence, n = Inf)
write.csv(evidence, file.path(out_dir, "curation_evidence_snrna.csv"), row.names = FALSE)

# 3. Broad marker DotPlot (Glut vs GABA vs Glia)
p_broad_dot <- DotPlot(obj, features = broad_markers, group.by = "clus_id") +
  RotatedAxis() +
  ggtitle("Broad Marker Genes by Raw Cluster")
print(p_broad_dot)

# 4. QC Violin Plots & Doublet check
p_qc_vln <- VlnPlot(obj, features = c("nCount_RNA", "perc_mito"),
                    group.by = "clus_id", pt.size = 0)
print(p_qc_vln)
if ("DF_class" %in% colnames(obj@meta.data)) {
  print(table(obj$clus_id, obj$DF_class))
}

# Heatmap 1: Broad marker genes per numbered cluster
m1 <- avg_scaled(obj, broad_markers, "clus_id")
ht1 <- Heatmap(m1, name = "scaled\nexpr", col = cols_expr,
               cluster_rows = FALSE, cluster_columns = TRUE,
               column_title = "Marker genes by cluster")
save_ht(ht1, "1_markers_by_cluster.pdf", 10, 5)
print(ht1)

# Heatmap 2: Purity heatmap (numbered cluster vs snRNA reference)
tab_purity <- table(obj$clus_id, obj$cluster_snrna)
pct_purity <- prop.table(tab_purity, 1)
ht2 <- Heatmap(pct_purity, name = "fraction\nof cluster",
               col = colorRamp2(c(0, 1), c("white", "darkgreen")),
               row_names_gp = gpar(fontsize = 8),
               column_names_gp = gpar(fontsize = 7),
               column_title = "Cluster vs snRNA-transferred label")
save_ht(ht2, "2_cluster_vs_snrna.pdf", 14, 7)
print(ht2)
manual <- c(
  C1  = "Glut-DACH2-1",           C2  = "Glut-DACH2-HVCra-Int",
  C3  = "Astro",                  C4  = "Glut-DACH2-HVCra-Int",
  C5  = "Oligo",                  C6  = "GABA-LGE-1",
  C7  = "GABA-MGE-SST",           C8  = "GABA-LGE",
  C9  = "Glut-DACH2-1",           C10 = "Glut-DACH2-unresolved",
  C11 = "GABA-MGE-PVALB",         C12 = "Glut-CACNA1H-2",
  C13 = "OPC",                    C14 = "Glut-DACH2-unresolved",
  C15 = "Glut-DACH2-3",           C16 = "GABA-CGE",
  C17 = "Glut-NB",                C18 = "Micro",
  C19 = "GABA-LGE-1",             C20 = "GABA-MGE-LAMP5",
  C21 = "Epen",                   C22 = "Exclude",
  C23 = "Oligo"
)

stopifnot(all(unique(obj$clus_id) %in% names(manual)))

# Assign manual labels and drop C22 ("Exclude")
obj$cluster_manual <- unname(manual[obj$clus_id])
obj <- subset(obj, cells = Cells(obj)[obj$cluster_manual != "Exclude"])
obj$cluster_manual <- droplevels(factor(obj$cluster_manual))
Idents(obj) <- "cluster_manual"
print(table(obj$cluster_manual))

# Save per-cell labels and evidence table
write.csv(
  data.frame(cell = Cells(obj), cluster_manual = obj$cluster_manual),
  file.path(out_dir, "cluster_manual_labels.csv"), row.names = FALSE
)

evidence_tbl <- data.frame(
  cluster = names(manual),
  label   = manual,
  note    = c("SLC17A6+ NECTIN3+, snRNA 0.46", "SLC17A6+, snRNA 0.39", "SLC1A2+, snRNA 0.79",
              "SLC17A6+, snRNA 0.42", "MBP+ PLP1+, snRNA 0.69", "GAD1+, snRNA 0.97",
              "GAD1+, snRNA 0.61", "GAD1+, LGE-1/2 split", "SLC17A6+ NECTIN3+, snRNA 0.77",
              "SLC17A6+, mixed reference", "GAD1+, PVALB-1/2 split", "SLC17A6+, snRNA 0.75",
              "PDGFRA+, snRNA 1.00", "SLC17A6+, mixed reference, separate island",
              "SLC17A6+, snRNA 0.44, separate island", "GAD1+, CGE-1/2 split",
              "SOX4+ EOMES+, snRNA 0.95", "CSF1R+, snRNA 0.87", "GAD1+, snRNA 0.71",
              "GAD1+, snRNA 1.00", "SPEF2+, reference split Epen/NSC", "only 1 cell",
              "MBP+ PLP1+ but SLC1A2+, 31 cells")
)
write.csv(evidence_tbl, file.path(out_dir, "manual_labels_evidence.csv"), row.names = FALSE)

# Heatmap 3: Manual labels vs snRNA reference
tab3 <- prop.table(table(obj$cluster_manual, obj$cluster_snrna), 1)
ht3 <- Heatmap(tab3, name = "fraction",
               col = colorRamp2(c(0, 1), c("white", "purple4")),
               row_names_gp = gpar(fontsize = 9),
               column_names_gp = gpar(fontsize = 7),
               column_title = "Manual label vs snRNA label")
save_ht(ht3, "3_manual_vs_snrna.pdf", 14, 6)
print(ht3)

# Heatmap 4a & 4b: Hormone genes by manual labels vs snRNA labels
ht4a <- Heatmap(avg_scaled(obj, genes, "cluster_manual"), name = "scaled\nexpr",
                col = cols_expr, cluster_rows = FALSE,
                column_title = "Hormone genes: Manual labels", column_names_rot = 60)
ht4b <- Heatmap(avg_scaled(obj, genes, "cluster_snrna"), name = "scaled\nexpr ",
                col = cols_expr, cluster_rows = FALSE,
                column_title = "Hormone genes: snRNA labels", column_names_rot = 60)
save_ht(ht4a, "4a_hormone_genes_manual.pdf", 8, 3.5)
save_ht(ht4b, "4b_hormone_genes_snrna.pdf", 16, 3.5)
print(ht4a)
print(ht4b)

# Heatmap 4c: Hormone genes on Glutamatergic cells only (GABA excluded)
obj_glut_hm <- subset(obj, cells = Cells(obj)[grepl("^Glut-", obj$cluster_manual)])
ht4c <- Heatmap(avg_scaled(obj_glut_hm, genes, "cluster_manual"), name = "scaled\nexpr",
                col = cols_expr, cluster_rows = FALSE,
                column_title = "Glutamatergic only: Manual labels", column_names_rot = 60)
save_ht(ht4c, "4c_hormone_genes_glut_manual.pdf", 6, 3.5)
print(ht4c)

# 1. Re-cluster unresolved Glut cells (C10 + C14)
unres <- subset(obj, cells = Cells(obj)[obj$clus_id %in% c("C10", "C14")])
unres <- RunPCA(unres, verbose = FALSE)
unres <- FindNeighbors(unres, dims = 1:10, verbose = FALSE)
unres <- FindClusters(unres, resolution = 0.5, verbose = FALSE)
print(table(unres$seurat_clusters, unres$clus_id))

# 2. Re-cluster mixed GABA-LGE cells (C8)
lge <- subset(obj, cells = Cells(obj)[obj$clus_id == "C8"])
lge <- RunPCA(lge, verbose = FALSE)
lge <- FindNeighbors(lge, dims = 1:10, verbose = FALSE)
lge <- FindClusters(lge, resolution = 0.5, verbose = FALSE)
print(table(lge$seurat_clusters, lge$cluster_snrna))

# 3. Assign provisional sub-cluster names to cluster_curated
obj$cluster_curated <- as.character(obj$cluster_manual)
obj$cluster_curated[Cells(unres)] <- paste0("Glut-DACH2-unres-", unres$seurat_clusters)
obj$cluster_curated[Cells(lge)]   <- paste0("GABA-LGE-", letters[as.numeric(as.character(lge$seurat_clusters)) + 1])
print(table(obj$cluster_curated))

# 4. Marker heatmap with curated sub-clusters
m_cur <- avg_scaled(obj, broad_markers, "cluster_curated")
ht_cur <- Heatmap(m_cur, name = "scaled\nexpr", col = cols_expr,
                  cluster_rows = FALSE, cluster_columns = TRUE,
                  column_title = "Marker genes by curated label")
save_ht(ht_cur, "heatmap_markers_curated.pdf", 12, 5)
print(ht_cur)
# Helper to subset by regex pattern on cluster_manual
subset_by_label <- function(o, pattern, label_col = "cluster_manual") {
  lab  <- as.character(o[[label_col]][, 1])
  keep <- !is.na(lab) & grepl(pattern, lab)
  stopifnot(any(keep))
  sub <- subset(o, cells = Cells(o)[keep])
  sub[[label_col]] <- droplevels(factor(sub[[label_col]][, 1]))
  sub
}

# Helper to generate and save UMAP, DotPlot, and 4-gene FeaturePlot
make_plots <- function(o, name, title_prefix, label_col = "cluster_manual") {
  Idents(o) <- label_col
  print(table(o[[label_col]][, 1]))
  
  p_umap <- DimPlot(o, group.by = label_col, reduction = reduction_cur,
                    label = TRUE, repel = TRUE) +
    coord_equal() +
    ggtitle(paste(title_prefix, "- UMAP"))
  
  p_dot <- DotPlot(o, features = genes, group.by = label_col) +
    coord_flip() +
    RotatedAxis() +
    ggtitle(paste(title_prefix, "- AR, CYP19A1, ESR1, ESR2"))
  
  p_feat <- FeaturePlot(o, features = genes, reduction = reduction_cur, ncol = 2)
  
  ggsave(file.path(fig_dir, paste0(name, "_umap.pdf")),       p_umap, width = 10, height = 7)
  ggsave(file.path(fig_dir, paste0(name, "_dotplot.pdf")),    p_dot,  width = 10, height = 5)
  ggsave(file.path(fig_dir, paste0(name, "_genes_umap.pdf")), p_feat, width = 10, height = 8)
  
  print(p_umap)
  print(p_dot)
  print(p_feat)
}

# 1. Full dataset (manual labels)
make_plots(obj, "full_manual", "Full Dataset")

# 2. Glutamatergic only (all Glut-* clusters; GABA excluded)
obj_glut <- subset_by_label(obj, "^Glut-")
make_plots(obj_glut, "glut_manual", "Glutamatergic Neurons")

# 3. Glut-Pre only (Glut-NB is the resolved progenitor cluster at this resolution)
obj_glut_pre <- subset_by_label(obj, "^Glut-NB$")
make_plots(obj_glut_pre, "glut_pre_manual", "Glut-Pre (Glut-NB)")

# --------------------------------------
gh_fig_dir <- file.path(out_dir, "github_figures")
dir.create(gh_fig_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Marker genes heatmap
png(file.path(gh_fig_dir, "01_marker_genes_heatmap.png"), width = 10, height = 5, units = "in", res = 300)
draw(ht1)
dev.off()

# 2. Full dataset UMAP
p_gh_umap <- DimPlot(obj, group.by = "cluster_manual", reduction = reduction_cur,
                     label = TRUE, repel = TRUE) +
  coord_equal() +
  ggtitle("Full Dataset - Curated Cell Types")
ggsave(file.path(gh_fig_dir, "02_full_dataset_umap.png"), p_gh_umap, width = 9, height = 6.5, dpi = 300)

# 3. Full dataset DotPlot
p_gh_dot_full <- DotPlot(obj, features = genes, group.by = "cluster_manual") +
  coord_flip() +
  RotatedAxis() +
  ggtitle("Full Dataset - AR, CYP19A1, ESR1, ESR2")
ggsave(file.path(gh_fig_dir, "03_full_dataset_dotplot.png"), p_gh_dot_full, width = 9, height = 4.5, dpi = 300)

# 4. Glutamatergic-only DotPlot (GABA excluded)
p_gh_dot_glut <- DotPlot(obj_glut, features = genes, group.by = "cluster_manual") +
  coord_flip() +
  RotatedAxis() +
  ggtitle("Glutamatergic Neurons - AR, CYP19A1, ESR1, ESR2")
ggsave(file.path(gh_fig_dir, "04_glutamatergic_dotplot.png"), p_gh_dot_glut, width = 7.5, height = 4.5, dpi = 300)
