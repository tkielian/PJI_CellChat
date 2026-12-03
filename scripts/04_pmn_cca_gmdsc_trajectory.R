# =============================================================================
# SCRIPT 04: NEUTROPHIL CCA INTEGRATION, G-MDSC SCORING & SLINGSHOT TRAJECTORY
# Source script preserved verbatim:
#   - temp5.R -> Supp. Fig. 8A-E (CCA overlays, G-MDSC violin stats, Slingshot)
# =============================================================================

# Ensure output directories exist
for (d in c("intermediates", "figures", "tables")) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}


# Load harmonized Seurat object generated in Script 01 and subset Neutrophils
pji_seurat <- readRDS(file.path("intermediates", "pji_seurat_harmonized.rds"))
pmn_subset <- subset(pji_seurat, subset = labels == "Neutrophils")

# =============================================================================
# MASTER PMN CCA INTEGRATION, G-MDSC RESCORING, VIOLIN STATS & TRAJECTORY SCRIPT
# Resolution: 0.15
# - Seurat v5 CCA Integration across Pt 2 & Pt 3 (res = 0.15)
# - Diagnostic Multi-Panel: Clusters, Patient Alignment, Compartment, G-MDSC Score
# - Statistical Violin Plot: G-MDSC Composite Score vs. Blood Baseline (Cluster 0)
# - Unsupervised Slingshot Trajectory: Root = Cluster 0, unconstrained terminus
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(viridis)
  library(ggsignif)
  library(SingleCellExperiment)
  library(slingshot)
  library(scales)
})

# -----------------------------------------------------------------------------
# 1. ASSAY RESET & METADATA PREPARATION
# -----------------------------------------------------------------------------
DefaultAssay(pmn_subset) <- "RNA"

if (!"Patient" %in% colnames(pmn_subset@meta.data)) {
  if ("Donor" %in% colnames(pmn_subset@meta.data)) {
    pmn_subset$Patient <- pmn_subset$Donor
  } else if ("Sample_name" %in% colnames(pmn_subset@meta.data)) {
    pmn_subset$Patient <- pmn_subset$Sample_name
  } else {
    pmn_subset$Patient <- sub("^[BT]_", "", sub("_[ACGT]+-\\d+$", "", rownames(pmn_subset@meta.data)))
  }
}
pmn_subset$Patient <- factor(gsub("[-_]", " ", as.character(pmn_subset$Patient)), levels = c("Pt 2", "Pt 3"))
pmn_subset$Compartment <- factor(as.character(pmn_subset$Compartment), levels = c("Blood", "Tissue"))

# Reset and split layers for native Seurat v5 CCA integration
if (inherits(pmn_subset[["RNA"]], "Assay5")) {
  pmn_subset[["RNA"]] <- JoinLayers(pmn_subset[["RNA"]])
}
pmn_subset[["RNA"]] <- split(pmn_subset[["RNA"]], f = pmn_subset$Patient)

# -----------------------------------------------------------------------------
# 2. NORMALIZATION, FEATURE SELECTION & CCA INTEGRATION
# -----------------------------------------------------------------------------
pmn_subset <- NormalizeData(pmn_subset, verbose = FALSE)
pmn_subset <- FindVariableFeatures(pmn_subset, selection.method = "vst", nfeatures = 2000, verbose = FALSE)

# Clean HVGs to eliminate patient clonality, ribosomal, and mitochondrial skew
hvg <- VariableFeatures(pmn_subset)
hvg_clean <- hvg[!grepl("^RP[SL]|^MT-|^TRA|^TRB|^TRG|^TRD|^IGH|^IGK|^IGL", hvg)]
VariableFeatures(pmn_subset) <- hvg_clean

pmn_subset <- ScaleData(pmn_subset, features = hvg_clean, verbose = FALSE)
pmn_subset <- RunPCA(pmn_subset, features = hvg_clean, npcs = 30, verbose = FALSE)

# Execute CCA Integration across donors
pmn_subset <- IntegrateLayers(
  object         = pmn_subset,
  method         = CCAIntegration,
  orig.reduction = "pca",
  new.reduction  = "integrated.cca",
  features       = hvg_clean,
  k.anchor       = 20,
  verbose        = FALSE
)

# Rejoin layers for downstream scoring and data querying
pmn_subset[["RNA"]] <- JoinLayers(pmn_subset[["RNA"]])

# -----------------------------------------------------------------------------
# 3. GRAPH CONSTRUCTION, COARSE CLUSTERING (RES 0.15) & UMAP PROJECTION
# -----------------------------------------------------------------------------
pmn_subset <- FindNeighbors(pmn_subset, reduction = "integrated.cca", dims = 1:20, verbose = FALSE)
pmn_subset <- FindClusters(pmn_subset, resolution = 0.15, verbose = FALSE)
pmn_subset$seurat_clusters <- Idents(pmn_subset)

pmn_subset <- RunUMAP(
  pmn_subset,
  reduction      = "integrated.cca",
  dims           = 1:20,
  reduction.name = "umap_cca",
  reduction.key  = "umapcca_",
  verbose        = FALSE
)

# -----------------------------------------------------------------------------
# 4. MMC6 G-MDSC GENE SIGNATURE SCORING
# -----------------------------------------------------------------------------
gmdsc_score1_raw <- c(
  "CCL2", "CCL4", "CCR2", "CD14", "CD274", "CD33", "CD34", "CD38", "CD80", 
  "CSF1", "CSF2", "CSF3", "CXC11", "CXC112", "CXCL2", "CXCL5", "CXCR2", 
  "CXCR4", "ENTPD1", "FOXP3", "IDO1", "IL10", "IL1B", "IL6", "IL8", 
  "ITGAM", "ITGAX", "NOS2", "PDCD1", "PTGS2", "PTPRC", "S100A8", "S100A9", 
  "STAT1", "STAT3", "STAT5A", "TGFB1", "TLR3", "TLR4", "TNF"
)

gmdsc_score2_raw <- c(
  "AQP9", "BCL2A1", "CCL18", "CCL20", "CD300E", "CTSC", "CXCL1", "CXCL2", 
  "CXCL3", "CXCL5", "CXCL6", "CXCR1", "CXCR2", "FCGR3B", "FGR", "FPR1", 
  "FPR2", "HCK", "HK3", "ICAM1", "IL15RA", "IL1R2", "IL2RA", "LILRA5", 
  "LILRA6", "LYN", "MEFV", "MMP12", "NCF2", "OSM", "PLAUR", "PTAFR", 
  "S100A12", "S100A8", "S100A9", "SERPINB8", "SLC11A1", "SOD2", "TREM1"
)

alias_map <- c("IL8" = "CXCL8", "CXC11" = "CXCL11", "CXC112" = "CXCL12")
std_genes <- function(genes, ref) {
  g <- unname(sapply(genes, function(x) if (x %in% names(alias_map)) alias_map[[x]] else x))
  intersect(g, ref)
}

score1_genes <- std_genes(gmdsc_score1_raw, rownames(pmn_subset))
score2_genes <- std_genes(gmdsc_score2_raw, rownames(pmn_subset))

pmn_subset <- AddModuleScore(pmn_subset, features = list(score1_genes), name = "G_MDSC_Score_1_", seed = 42)
pmn_subset <- AddModuleScore(pmn_subset, features = list(score2_genes), name = "G_MDSC_Score_2_", seed = 42)
pmn_subset$G_MDSC_Score_1   <- pmn_subset$G_MDSC_Score_1_1
pmn_subset$G_MDSC_Score_2   <- pmn_subset$G_MDSC_Score_2_1
pmn_subset$G_MDSC_Composite <- (pmn_subset$G_MDSC_Score_1 + pmn_subset$G_MDSC_Score_2) / 2

# Cluster summary metrics
coarse_summary <- pmn_subset@meta.data %>%
  group_by(seurat_clusters) %>%
  summarise(
    Total_Cells     = n(),
    Pt2_Cells       = sum(Patient == "Pt 2"),
    Pt3_Cells       = sum(Patient == "Pt 3"),
    Pt_Entropy_Pct  = round(min(Pt2_Cells, Pt3_Cells) / Total_Cells * 100, 1),
    Tissue_Cells    = sum(Compartment == "Tissue"),
    Blood_Cells     = sum(Compartment == "Blood"),
    Tissue_Pct      = round((Tissue_Cells / Total_Cells) * 100, 1),
    Mean_GMDSC      = round(mean(G_MDSC_Composite), 3),
    Median_GMDSC    = round(median(G_MDSC_Composite), 3),
    .groups         = "drop"
  ) %>%
  arrange(desc(Mean_GMDSC))

cat("\n=== COARSE CCA CLUSTER SUMMARY (RES 0.15) ===\n")
print(as.data.frame(coarse_summary))

# -----------------------------------------------------------------------------
# 5. FIGURE 1: 4-PANEL DIAGNOSTIC CCA OVERLAY GRID
# -----------------------------------------------------------------------------
comp_cols    <- c("Blood" = "#2166AC", "Tissue" = "#B2182B")
patient_cols <- c("Pt 2" = "#1B9E77", "Pt 3" = "#D95F02")

theme_pmn_umap <- theme_classic(base_size = 12) +
  theme(
    plot.title      = element_text(face = "bold", size = 13.5, hjust = 0.5, margin = margin(b = 6)),
    axis.title.x    = element_text(face = "bold", size = 11, margin = margin(t = 6)),
    axis.title.y    = element_text(face = "bold", size = 11, margin = margin(r = 6)),
    axis.text       = element_text(face = "bold", color = "#222222", size = 9.5),
    legend.position = "bottom",
    legend.title    = element_blank(),
    legend.text     = element_text(face = "bold", size = 10),
    panel.border    = element_rect(color = "#222222", fill = NA, linewidth = 0.85),
    aspect.ratio    = 1
  )

p_clust <- DimPlot(
  pmn_subset,
  reduction  = "umap_cca",
  group.by   = "seurat_clusters",
  label      = TRUE,
  label.size = 5.5,
  pt.size    = 0.4
) +
  theme_pmn_umap +
  labs(title = "CCA Clusters (Res 0.15)", x = "UMAP 1", y = "UMAP 2")

p_comp <- DimPlot(
  pmn_subset,
  reduction = "umap_cca",
  group.by  = "Compartment",
  cols      = comp_cols,
  order     = c("Tissue", "Blood"),
  pt.size   = 0.4
) +
  theme_pmn_umap +
  labs(title = "Compartment (Blood vs. Tissue)", x = "UMAP 1", y = "UMAP 2")

p_pt <- DimPlot(
  pmn_subset,
  reduction = "umap_cca",
  group.by  = "Patient",
  cols      = patient_cols,
  pt.size   = 0.4
) +
  theme_pmn_umap +
  labs(title = "Patient Alignment (CCA)", x = "UMAP 1", y = "UMAP 2")

p_score <- FeaturePlot(
  pmn_subset,
  reduction = "umap_cca",
  features  = "G_MDSC_Composite",
  pt.size   = 0.4
) +
  scale_color_viridis_c(option = "inferno") +
  theme_pmn_umap +
  theme(legend.position = "right") +
  labs(title = "G-MDSC Composite Score", x = "UMAP 1", y = "UMAP 2")

fig_overlays <- (p_clust | p_comp) / (p_pt | p_score) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(size = 16, face = "bold"))

ggsave(file.path("figures", "Figure_Master_PMN_CCA_Overlays.png"), plot = fig_overlays, width = 11.5, height = 11.0, dpi = 300, bg = "white")

# -----------------------------------------------------------------------------
# 6. FIGURE 2: STATISTICAL VIOLIN PLOT (CLEAN SIGNIFICANCE ANCHORS & 2:1 RATIO)
# -----------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})

plot_meta <- pmn_subset@meta.data %>% 
  mutate(Cluster = as.character(seurat_clusters))

baseline_cluster <- "0"
baseline_scores <- plot_meta %>% 
  filter(Cluster == baseline_cluster) %>% 
  pull(G_MDSC_Composite)

tissue_clusters_eval <- coarse_summary %>% 
  filter(Tissue_Pct >= 50) %>% 
  pull(seurat_clusters) %>% 
  as.character()

# Statistical testing vs. Blood Baseline (Cluster 0)
stat_results <- list()
for (cl in tissue_clusters_eval) {
  cl_scores <- plot_meta %>% filter(Cluster == cl) %>% pull(G_MDSC_Composite)
  wt <- wilcox.test(cl_scores, baseline_scores, alternative = "two.sided")
  stat_results[[cl]] <- data.frame(
    Cluster    = cl,
    P_Value    = wt$p.value,
    Mean_Delta = mean(cl_scores) - mean(baseline_scores),
    stringsAsFactors = FALSE
  )
}

stat_df <- bind_rows(stat_results) %>%
  mutate(
    FDR_P_Adj = p.adjust(P_Value, method = "BH"),
    Label = case_when(
      FDR_P_Adj < 0.0001 ~ "****",
      FDR_P_Adj < 0.001  ~ "***",
      FDR_P_Adj < 0.01   ~ "**",
      FDR_P_Adj < 0.05   ~ "*",
      TRUE               ~ "ns"
    )
  )

# Calculate global peak and place all labels along a clean, uniform ceiling
global_max_data <- max(plot_meta$G_MDSC_Composite, na.rm = TRUE)
label_tier_y    <- global_max_data + 0.12  # Clean overhead clearance
y_upper_limit   <- label_tier_y + 0.10     # Top breathing room

stat_annotations <- stat_df %>%
  mutate(y_pos = label_tier_y)

cluster_levels <- levels(pmn_subset$seurat_clusters)
plot_meta$Cluster_Factor <- factor(plot_meta$Cluster, levels = cluster_levels)

pub_palette <- c(
  "0" = "#7F7F7F",  # Blood Root Baseline (Neutral Grey)
  "1" = "#D95F02",  # G-MDSC Enriched (Warm Ochre)
  "2" = "#1F78B4",  # Mature Synovial PMN (Classic Blue)
  "3" = "#33A02C",  # Green
  "4" = "#FB9A99",  # Soft Red/Pink
  "5" = "#6A3D9A",  # Deep Violet
  "6" = "#B15928"   # Tan
)

p_vln <- ggplot(plot_meta, aes(x = Cluster_Factor, y = G_MDSC_Composite, fill = Cluster)) +
  # trim = TRUE truncates density tails at actual max/min, preventing needle spikes
  geom_violin(
    scale     = "width", 
    trim      = TRUE, 
    linewidth = 0.55, 
    color     = "#111111", 
    alpha     = 0.85
  ) +
  # Clean median + IQR boxplot anchor
  geom_boxplot(
    width         = 0.12, 
    fill          = "#FFFFFF", 
    color         = "#111111", 
    linewidth     = 0.55, 
    outlier.shape = NA,
    alpha         = 0.95
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey55", linewidth = 0.5) +
  # Significance labels anchored uniformly above all distributions
  geom_text(
    data        = stat_annotations,
    aes(x = Cluster, y = y_pos, label = Label),
    inherit.aes = FALSE,
    fontface    = "bold",
    size        = 4.5,
    color       = "#111111"
  ) +
  scale_fill_manual(values = pub_palette) +
  theme_classic(base_size = 12) +
  theme(
    plot.title         = element_text(face = "bold", hjust = 0.5, size = 13.5, margin = margin(b = 4)),
    plot.subtitle      = element_text(hjust = 0.5, size = 10.5, color = "grey35", margin = margin(b = 10)),
    axis.title.x       = element_text(face = "bold", size = 11.5, margin = margin(t = 8)),
    axis.title.y       = element_text(face = "bold", size = 11.5, margin = margin(r = 8)),
    axis.text.x        = element_text(face = "bold", color = "#111111", size = 10.5),
    axis.text.y        = element_text(face = "bold", color = "#111111", size = 10.5),
    axis.line          = element_line(linewidth = 0.6, color = "#222222"),
    panel.grid.major.y = element_line(color = "grey92", linewidth = 0.35),
    legend.position    = "none",
    plot.margin        = margin(t = 12, r = 16, b = 12, l = 16)
  ) +
  labs(
    title    = "Composite G-MDSC Score Across Coarse PMN Clusters",
    subtitle = "Wilcoxon rank-sum test vs. Blood Baseline (Cluster 0); asterisks denote FDR-adjusted p-values",
    x        = "Neutrophil Cluster (Resolution 0.15)",
    y        = "Composite Module Score"
  ) +
  coord_cartesian(ylim = c(-0.12, y_upper_limit))

# -----------------------------------------------------------------------------
# EXPORT AT 2:1 RATIO (10.0" width x 5.0" height)
# -----------------------------------------------------------------------------
ggsave(file.path("figures", "Figure_Master_GMDSC_Violin_Stats_Publication.png"), 
       plot   = p_vln, 
       width  = 10.0, 
       height = 5.0, 
       dpi    = 300, 
       bg     = "white")

ggsave(file.path("figures", "Figure_Master_GMDSC_Violin_Stats_Publication.pdf"), 
       plot   = p_vln, 
       width  = 10.0, 
       height = 5.0, 
       bg     = "white")

# =============================================================================
# REVISED SECTION 7: SLINGSHOT TRAJECTORY EXCLUDING CLUSTERS 5 & 6
# Root = Cluster 0, Unconstrained Terminus across Clusters 0, 1, 2, 3, 4
# =============================================================================

# 1. Subset SingleCellExperiment to exclude micro-clusters 5 and 6
cells_keep <- rownames(pmn_subset@meta.data)[!pmn_subset$seurat_clusters %in% c("5", "6")]
cat(sprintf("Retaining %d cells across primary clusters (excluding Clusters 5 & 6)\n", length(cells_keep)))

sce_filtered <- as.SingleCellExperiment(pmn_subset[, cells_keep], assay = "RNA")
colData(sce_filtered)$seurat_clusters <- droplevels(factor(colData(sce_filtered)$seurat_clusters))

# 2. Run Slingshot on filtered primary clusters in CCA space
sce_filtered <- slingshot(
  sce_filtered,
  clusterLabels = as.character(colData(sce_filtered)$seurat_clusters),
  reducedDim    = "INTEGRATED.CCA",
  start.clus    = "0",
  end.clus      = NULL
)

# 3. Inspect Discovered Lineages
lineages_clean <- slingLineages(sce_filtered)
cat("\n=== CLEANED SLINGSHOT LINEAGES (EXCLUDING CLUSTERS 5 & 6) ===\n")
for (i in seq_along(lineages_clean)) {
  cat(sprintf("Lineage %d: %s (Terminus: Cluster %s)\n", 
              i, paste(lineages_clean[[i]], collapse = " -> "), tail(lineages_clean[[i]], 1)))
}

# 4. Map Filtered Lineage Pseudotime back to Seurat metadata
# Initialize with NA for excluded cells
pmn_subset$Slingshot_Filtered_L1 <- NA
pt_mat_clean <- slingPseudotime(sce_filtered)

pt_l1_raw <- pt_mat_clean[, 1]
pt_l1_scaled <- (pt_l1_raw - min(pt_l1_raw, na.rm = TRUE)) / 
  (max(pt_l1_raw, na.rm = TRUE) - min(pt_l1_raw, na.rm = TRUE))

pmn_subset$Slingshot_Filtered_L1[cells_keep] <- pt_l1_scaled

# 5. Extract Smooth Principal Curves in 2D UMAP Space
sce_umap_clean <- sce_filtered
reducedDim(sce_umap_clean, "UMAP_CCA") <- Embeddings(pmn_subset, "umap_cca")[cells_keep, ]

sce_umap_clean <- slingshot(
  sce_umap_clean,
  clusterLabels = as.character(colData(sce_umap_clean)$seurat_clusters),
  reducedDim    = "UMAP_CCA",
  start.clus    = "0",
  end.clus      = NULL
)

curve_list_clean <- slingCurves(sce_umap_clean)
curve_dfs_clean <- lapply(seq_along(curve_list_clean), function(i) {
  crv <- curve_list_clean[[i]]$s[curve_list_clean[[i]]$ord, 1:2]
  df <- as.data.frame(crv)
  colnames(df) <- c("UMAP_1", "UMAP_2")
  df$Lineage <- paste0("Lineage ", i)
  return(df)
})
curves_df_clean <- bind_rows(curve_dfs_clean)

# 6. Panel A: Pseudotime on UMAP (Excluded clusters rendered in grey88)
p_traj_umap_clean <- FeaturePlot(
  pmn_subset,
  reduction = "umap_cca",
  features  = "Slingshot_Filtered_L1",
  pt.size   = 0.45
) +
  scale_color_viridis_c(option = "magma", na.value = "grey88") +
  theme_pmn_umap +
  theme(legend.position = "right") +
  labs(
    title = paste0("Trajectory: Blood Root 0 -> Terminus ", tail(lineages_clean[[1]], 1)),
    subtitle = "Grey cells: Excluded Clusters 5 & 6",
    x     = "UMAP 1",
    y     = "UMAP 2"
  )

# 7. Panel B: Principal Curves overlay
umap_coords_all <- as.data.frame(Embeddings(pmn_subset, "umap_cca"))
colnames(umap_coords_all) <- c("UMAP_1", "UMAP_2")
umap_coords_all$Cluster <- pmn_subset$seurat_clusters

p_traj_curves_clean <- ggplot() +
  geom_point(data = umap_coords_all, aes(x = UMAP_1, y = UMAP_2, color = Cluster), size = 0.35, alpha = 0.35) +
  geom_path(data = curves_df_clean, aes(x = UMAP_1, y = UMAP_2, group = Lineage), color = "black", linewidth = 1.35, lineend = "round") +
  geom_path(data = curves_df_clean, aes(x = UMAP_1, y = UMAP_2, color = Lineage), linewidth = 0.85, lineend = "round") +
  theme_classic(base_size = 12) +
  theme(
    plot.title      = element_text(face = "bold", size = 13.5, hjust = 0.5),
    plot.subtitle   = element_text(size = 11, hjust = 0.5, color = "grey30"),
    axis.title.x    = element_text(face = "bold", size = 11, margin = margin(t = 6)),
    axis.title.y    = element_text(face = "bold", size = 11, margin = margin(r = 6)),
    axis.text       = element_text(face = "bold", color = "#222222", size = 9.5),
    panel.border    = element_rect(color = "#222222", fill = NA, linewidth = 0.85),
    aspect.ratio    = 1,
    legend.position = "right"
  ) +
  labs(
    title    = "Cleaned Trajectory Backbone Curves",
    subtitle = "MST fit strictly across Clusters 0, 1, 2, 3, 4",
    x        = "UMAP 1",
    y        = "UMAP 2"
  )

fig_trajectory_clean <- (p_traj_umap_clean | p_traj_curves_clean) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(size = 16, face = "bold"))

ggsave(file.path("figures", "Figure_Master_Trajectory_Slingshot_Root0_Filtered.png"),
  plot   = fig_trajectory_clean,
  width  = 13.5,
  height = 6.0,
  dpi    = 300,
  bg     = "white"
)

cat("Successfully exported Figure_Master_Trajectory_Slingshot_Root0_Filtered.png\n")

# Save CCA-clustered PMN object for Script 05
saveRDS(pmn_subset, file = file.path("intermediates", "pmn_cca_clustered.rds"))
cat("Saved intermediates/pmn_cca_clustered.rds\n")
