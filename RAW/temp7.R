# =============================================================================
# SEURAT v5 CCA INTEGRATION (FORCING PATIENT PMN ALIGNMENT)
# =============================================================================
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(viridis)

DefaultAssay(pmn_subset) <- "RNA"

# 1. Ensure clean Patient metadata
if (!"Patient" %in% colnames(pmn_subset@meta.data)) {
  pmn_subset$Patient <- pmn_subset$Donor
}
pmn_subset$Patient <- factor(gsub("[-_]", " ", as.character(pmn_subset$Patient)), levels = c("Pt 2", "Pt 3"))
pmn_subset$Compartment <- factor(as.character(pmn_subset$Compartment), levels = c("Blood", "Tissue"))

# 2. Join layers to reset, then split by Patient
if (inherits(pmn_subset[["RNA"]], "Assay5")) {
  pmn_subset[["RNA"]] <- JoinLayers(pmn_subset[["RNA"]])
}
pmn_subset[["RNA"]] <- split(pmn_subset[["RNA"]], f = pmn_subset$Patient)

# 3. Normalize and find shared HVGs across split patient layers
pmn_subset <- NormalizeData(pmn_subset, verbose = FALSE)
pmn_subset <- FindVariableFeatures(pmn_subset, selection.method = "vst", nfeatures = 2000, verbose = FALSE)

# Clean HVGs to prevent patient-specific TCR/BCR/Mito driving anchors
hvg <- VariableFeatures(pmn_subset)
hvg_clean <- hvg[!grepl("^RP[SL]|^MT-|^TRA|^TRB|^TRG|^TRD|^IGH|^IGK|^IGL", hvg)]
VariableFeatures(pmn_subset) <- hvg_clean

pmn_subset <- ScaleData(pmn_subset, features = hvg_clean, verbose = FALSE)
pmn_subset <- RunPCA(pmn_subset, features = hvg_clean, npcs = 30, verbose = FALSE)

# 4. Execute CCA Integration across Patient layers (Finds MNN pairs across donors)
pmn_subset <- IntegrateLayers(
  object        = pmn_subset,
  method        = CCAIntegration,
  orig.reduction = "pca",
  new.reduction = "integrated.cca",
  features      = hvg_clean,
  k.anchor      = 20,
  verbose       = TRUE
)

# 5. Rejoin layers for downstream scoring and expression analysis
pmn_subset[["RNA"]] <- JoinLayers(pmn_subset[["RNA"]])

# 6. Cluster and project UMAP using the integrated CCA space
pmn_subset <- FindNeighbors(pmn_subset, reduction = "integrated.cca", dims = 1:20, verbose = FALSE)
pmn_subset <- FindClusters(pmn_subset, resolution = 0.15, verbose = FALSE)
pmn_subset <- RunUMAP(
  pmn_subset, 
  reduction      = "integrated.cca", 
  dims           = 1:20, 
  reduction.name = "umap_cca",
  reduction.key  = "umapcca_",
  verbose        = FALSE
)

# 7. Print donor distribution across new clusters
cat("\n=== CCA-INTEGRATED CELL DISTRIBUTION PER CLUSTER ACROSS PATIENTS ===\n")
print(table(Cluster = pmn_subset$seurat_clusters, Patient = pmn_subset$Patient))

# =============================================================================
# RE-SCORE MMC6 G-MDSC SIGNATURES & PLOT CCA-INTEGRATED OVERLAYS
# =============================================================================

# Re-score mmc6 gene sets
pmn_subset <- AddModuleScore(pmn_subset, features = list(score1_genes), name = "G_MDSC_Score_1_", seed = 42)
pmn_subset <- AddModuleScore(pmn_subset, features = list(score2_genes), name = "G_MDSC_Score_2_", seed = 42)
pmn_subset$G_MDSC_Score_1   <- pmn_subset$G_MDSC_Score_1_1
pmn_subset$G_MDSC_Score_2   <- pmn_subset$G_MDSC_Score_2_1
pmn_subset$G_MDSC_Composite <- (pmn_subset$G_MDSC_Score_1 + pmn_subset$G_MDSC_Score_2) / 2

# Rank clusters by composite G-MDSC score
cca_rankings <- pmn_subset@meta.data %>%
  group_by(seurat_clusters) %>%
  summarise(
    Total_Cells     = n(),
    Pt2_Cells       = sum(Patient == "Pt 2"),
    Pt3_Cells       = sum(Patient == "Pt 3"),
    Pt_Entropy_Pct  = round(min(Pt2_Cells, Pt3_Cells) / Total_Cells * 100, 1),
    Tissue_Pct      = round(mean(Compartment == "Tissue") * 100, 1),
    Mean_Composite  = round(mean(G_MDSC_Composite), 3),
    .groups         = "drop"
  ) %>%
  arrange(desc(Mean_Composite))

cat("\n=== CCA-INTEGRATED NEUTROPHIL CLUSTERS (RANKED BY G-MDSC SCORE) ===\n")
print(as.data.frame(cca_rankings))

max_gmdsc_cluster <- as.character(cca_rankings$seurat_clusters[1])
pmn_subset$GMDSC_Identity <- ifelse(
  pmn_subset$seurat_clusters == max_gmdsc_cluster,
  "G-MDSC (Cluster Enriched)",
  "Mature/Conventional PMN"
)

# 4-Panel Composite Figure on 'umap_cca'
comp_cols    <- c("Blood" = "#2166AC", "Tissue" = "#B2182B")
patient_cols <- c("Pt 2" = "#1B9E77", "Pt 3" = "#D95F02")

theme_umap <- theme_classic(base_size = 12) +
  theme(
    plot.title      = element_text(face = "bold", size = 13, hjust = 0.5),
    axis.title      = element_text(face = "bold", size = 11),
    axis.text       = element_text(face = "bold", color = "#222222", size = 9.5),
    legend.position = "bottom",
    legend.title    = element_blank(),
    legend.text     = element_text(face = "bold", size = 10),
    panel.border    = element_rect(color = "#222222", fill = NA, linewidth = 0.85),
    aspect.ratio    = 1
  )

p_cca_clust <- DimPlot(pmn_subset, reduction = "umap_cca", group.by = "seurat_clusters", label = TRUE, label.size = 5) +
  theme_umap + labs(title = "CCA-Integrated Clusters", x = "UMAP 1", y = "UMAP 2")

p_cca_comp <- DimPlot(pmn_subset, reduction = "umap_cca", group.by = "Compartment", cols = comp_cols, order = c("Tissue", "Blood")) +
  theme_umap + labs(title = "Compartment (Blood vs. Tissue)", x = "UMAP 1", y = "UMAP 2")

p_cca_pt <- DimPlot(pmn_subset, reduction = "umap_cca", group.by = "Patient", cols = patient_cols) +
  theme_umap + labs(title = "Patient Alignment (CCA)", x = "UMAP 1", y = "UMAP 2")

p_cca_score <- FeaturePlot(pmn_subset, reduction = "umap_cca", features = "G_MDSC_Composite", pt.size = 0.4) +
  scale_color_viridis_c(option = "inferno") +
  theme_umap + theme(legend.position = "right") +
  labs(title = "G-MDSC Composite Score", x = "UMAP 1", y = "UMAP 2")

cca_composite_grid <- (p_cca_clust | p_cca_comp) / (p_cca_pt | p_cca_score) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(size = 16, face = "bold"))

ggsave(
  "Figure_Neutrophils_CCA_Integrated_Overlays.png",
  plot   = cca_composite_grid,
  width  = 11.0,
  height = 10.5,
  dpi    = 300,
  bg     = "white"
)

