# =============================================================================
# SCRIPT 01: QC, HARMONY INTEGRATION, GLOBAL PSEUDOBULK DE & FINE SUBTYPES
# Source scripts preserved verbatim:
#   - Figure 2 Script (Updated).R  -> Fig. 1, Supp. Fig. 2, Supp. Fig. 3A-B
#   - Figure 3 Script (Updated).R  -> Fig. 2A-D & cell count contingency table
#   - temp1.R (metadata injection) + Untitled1.R -> Supp. Fig. 4 donut charts
# =============================================================================

# Ensure output directories exist
for (d in c("intermediates", "figures", "tables")) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}


# =============================================================================
# FIGURE 1: GLOBAL PSEUDOBULK DIFFERENTIAL EXPRESSION PIPELINE
# Paired Model: ~ Patient + Compartment (Pt 2 & Pt 3, Blood vs. Tissue)
# Harmonized with comp_cols and CellChat publication theme
# =============================================================================
library(Seurat)
library(DESeq2)
library(ggplot2)
library(ggrepel)
library(ComplexHeatmap)
library(circlize)
library(clusterProfiler)
library(org.Hs.eg.db)
library(Matrix)
library(dplyr)

comp_cols <- c("Blood" = "#2166AC", "Tissue" = "#B2182B")

# -----------------------------------------------------------------------------
# 1. DATA LOAD & SEURAT SETUP
# -----------------------------------------------------------------------------
label_map <- c(
  "Monocyte"    = "Monocytes",
  "Neutrophils" = "Neutrophils",
  "NK_cell"     = "NK Cells",
  "Other"       = "Unclassified",
  "T_cells"     = "T Cells"
)

load_sample <- function(h5_path, csv_path, sample_name) {
  counts <- Read10X_h5(h5_path)
  if (is.list(counts)) {
    if ("Gene Expression" %in% names(counts)) {
      counts <- counts[["Gene Expression"]]
    } else {
      counts <- counts[[1]] 
    }
  }
  meta <- read.csv(csv_path, row.names = 1, check.names = FALSE)
  common_cells <- intersect(colnames(counts), rownames(meta))
  counts <- counts[, common_cells]
  meta <- meta[common_cells, , drop = FALSE]
  
  meta$labels <- as.character(meta$pruned.labels)
  meta$labels[is.na(meta$labels)] <- "Other"
  meta$labels <- ifelse(meta$labels %in% names(label_map), 
                        label_map[meta$labels], 
                        "Unclassified")
  meta$labels <- as.factor(meta$labels)
  meta$labels <- droplevels(meta$labels)
  
  meta$Sample_name <- sample_name
  colnames(counts) <- paste0(sample_name, "_", colnames(counts))
  rownames(meta) <- paste0(sample_name, "_", rownames(meta))
  
  return(list(counts = counts, meta = meta))
}

base_dir <- "data/"

# Load matched donor pairs only (omitting PJI 1 Blood)
b2 <- load_sample(paste0(base_dir, "PJI 2 Blood.h5"), paste0(base_dir, "PJI2B_main.csv"), "Pt_2")
b5 <- load_sample(paste0(base_dir, "PJI 5 Blood.h5"), paste0(base_dir, "PJI5B_main.csv"), "Pt_3")
t2 <- load_sample(paste0(base_dir, "PJI 2 Tissue.h5"), paste0(base_dir, "PJI2T_main.csv"), "Pt_2")
t5 <- load_sample(paste0(base_dir, "PJI 5 Tissue.h5"), paste0(base_dir, "PJI5T_main.csv"), "Pt_3")

# Combine Blood Compartment
counts_blood <- cbind(b2$counts, b5$counts)
meta_blood <- rbind(b2$meta, b5$meta)
meta_blood$Compartment <- "Blood"
colnames(counts_blood) <- paste0("B_", colnames(counts_blood))
rownames(meta_blood) <- paste0("B_", rownames(meta_blood))

# Combine Tissue Compartment
counts_tissue <- cbind(t2$counts, t5$counts)
meta_tissue <- rbind(t2$meta, t5$meta)
meta_tissue$Compartment <- "Tissue"
colnames(counts_tissue) <- paste0("T_", colnames(counts_tissue))
rownames(meta_tissue) <- paste0("T_", rownames(meta_tissue))

# Merge and Initialize Seurat
merged_counts <- cbind(counts_blood, counts_tissue)
merged_meta <- rbind(meta_blood, meta_tissue)
options(future.globals.maxSize = 4000 * 1024^2)

pji_seurat <- CreateSeuratObject(counts = merged_counts, meta.data = merged_meta)
pji_seurat <- NormalizeData(pji_seurat, normalization.method = "LogNormalize", scale.factor = 10000)

# Synchronize with the 4 CellChat lineages
pji_seurat <- subset(pji_seurat, subset = labels %in% c("Neutrophils", "Monocytes", "NK Cells", "T Cells"))
pji_seurat$labels <- droplevels(pji_seurat$labels)

# -----------------------------------------------------------------------------
# 2. PAIRED PSEUDOBULK DESEQ2 ANALYSIS
# -----------------------------------------------------------------------------
pji_seurat$Sample_ID <- paste0(pji_seurat$Sample_name, "_", pji_seurat$Compartment)

# Aggregate counts and cast to standard integer matrix
agg_out <- AggregateExpression(pji_seurat, group.by = "Sample_ID", assays = "RNA", return.seurat = FALSE)
pseudo_counts <- as.matrix(round(agg_out$RNA))

# Robust metadata parsing handling hyphens and underscores
pseudo_meta <- data.frame(
  row.names = colnames(pseudo_counts),
  Compartment = factor(
    ifelse(grepl("Tissue", colnames(pseudo_counts), ignore.case = TRUE), "Tissue", "Blood"), 
    levels = c("Blood", "Tissue")
  ),
  Patient = factor(
    ifelse(grepl("Pt[-_]?2", colnames(pseudo_counts)), "Pt_2", "Pt_3"), 
    levels = c("Pt_2", "Pt_3")
  )
)

print(pseudo_meta)
print(table(pseudo_meta$Patient, pseudo_meta$Compartment))

# Run Paired Model
dds <- DESeqDataSetFromMatrix(
  countData = pseudo_counts, 
  colData   = pseudo_meta, 
  design    = ~ Patient + Compartment
)
dds <- DESeq(dds)
rld <- vst(dds, blind = FALSE)

# Extract tissue-vs-blood contrast controlling for patient baseline
res <- results(dds, contrast = c("Compartment", "Tissue", "Blood"))
res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)
res_df_sorted <- res_df[order(res_df$padj), ]

volcano_cols <- c(
  "Upregulated in Tissue" = unname(comp_cols["Tissue"]),
  "Upregulated in Blood"  = unname(comp_cols["Blood"]),
  "Not Significant"       = "#C5C5C5"
)

# -----------------------------------------------------------------------------
# PANEL A: PSEUDOBULK PCA PLOT
# -----------------------------------------------------------------------------
pca_data <- plotPCA(rld, intgroup = c("Compartment", "Patient"), returnData = TRUE)
percentVar <- round(100 * attr(pca_data, "percentVar"))

pca_plot_clean <- ggplot(pca_data, aes(x = PC1, y = PC2, color = Compartment)) +
  geom_point(aes(shape = Patient, fill = Compartment), size = 5.0, stroke = 1.0, color = "#222222") +
  scale_shape_manual(values = c("Pt_2" = 21, "Pt_3" = 24)) +
  scale_color_manual(values = comp_cols) +
  scale_fill_manual(values = comp_cols) +
  theme_classic(base_size = 12) +
  theme(
    panel.grid.major = element_line(color = "#EBEBEB", linewidth = 0.4),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "#222222", fill = NA, linewidth = 0.8),
    axis.line = element_blank(),
    axis.text = element_text(color = "#222222", face = "bold", size = 10.5),
    axis.title.x = element_text(face = "bold", size = 12, margin = margin(t = 6)),
    axis.title.y = element_text(face = "bold", size = 12, margin = margin(r = 6)),
    plot.title = element_text(face = "bold", size = 13.5, hjust = 0, margin = margin(b = 6)),
    legend.position = "top",
    legend.justification = "right",
    legend.title = element_blank(),
    legend.text = element_text(face = "bold", size = 10.5),
    legend.key.size = unit(3.5, "mm"),
    aspect.ratio = 1,
    plot.margin = margin(t = 8, r = 10, b = 8, l = 8)
  ) +
  labs(
    title = "Pseudobulk PCA (Tissue vs. Blood)",
    x = paste0("PC1: ", percentVar[1], "% variance"),
    y = paste0("PC2: ", percentVar[2], "% variance")
  )

ggsave(file.path("figures", "Figure_1A_PCA_Final.png"), plot = pca_plot_clean, width = 5.5, height = 5.5, dpi = 300, bg = "white")

# -----------------------------------------------------------------------------
# PANEL B: DESEQ2 VOLCANO PLOT
# -----------------------------------------------------------------------------
res_df_clean <- res_df[!is.na(res_df$padj), ]
res_df_clean$padj[res_df_clean$padj == 0] <- 1e-320

res_df_clean$Significance <- "Not Significant"
res_df_clean$Significance[res_df_clean$log2FoldChange > 1 & res_df_clean$padj < 0.05] <- "Upregulated in Tissue"
res_df_clean$Significance[res_df_clean$log2FoldChange < -1 & res_df_clean$padj < 0.05] <- "Upregulated in Blood"
res_df_clean$Significance <- factor(
  res_df_clean$Significance, 
  levels = c("Upregulated in Tissue", "Upregulated in Blood", "Not Significant")
)

res_df_clean$volcano_score <- -log10(res_df_clean$padj) * abs(res_df_clean$log2FoldChange)

tissue_sig <- res_df_clean[res_df_clean$Significance == "Upregulated in Tissue", ]
blood_sig  <- res_df_clean[res_df_clean$Significance == "Upregulated in Blood", ]

top_tissue_genes <- head(tissue_sig[order(-tissue_sig$volcano_score), "gene"], 15)
top_blood_genes  <- head(blood_sig[order(-blood_sig$volcano_score), "gene"], 15)
genes_to_label   <- c(top_tissue_genes, top_blood_genes)

res_df_clean$delabel <- ifelse(res_df_clean$gene %in% genes_to_label, res_df_clean$gene, NA)

volcano_plot_labeled <- ggplot(res_df_clean, aes(x = log2FoldChange, y = -log10(padj), color = Significance, label = delabel)) +
  geom_point(alpha = 0.85, size = 1.6, stroke = 0) +
  scale_color_manual(values = volcano_cols) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "#666666", linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#666666", linewidth = 0.5) +
  geom_text_repel(
    size = 3.6, 
    max.overlaps = Inf, 
    fontface = "bold", 
    box.padding = 0.8, 
    point.padding = 0.4, 
    segment.color = '#777777',
    segment.size = 0.35,
    bg.color = "white", 
    bg.r = 0.15, 
    show.legend = FALSE
  ) +
  theme_classic(base_size = 12) +
  theme(
    panel.grid.major = element_line(color = "#EBEBEB", linewidth = 0.4),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "#222222", fill = NA, linewidth = 0.8),
    axis.line = element_blank(),
    axis.text = element_text(color = "#222222", face = "bold", size = 10.5),
    axis.title.x = element_text(face = "bold", size = 12, margin = margin(t = 6)),
    axis.title.y = element_text(face = "bold", size = 12, margin = margin(r = 6)),
    plot.title = element_text(face = "bold", size = 13.5, hjust = 0, margin = margin(b = 6)),
    legend.position = "top",
    legend.justification = "right",
    legend.title = element_blank(),
    legend.text = element_text(face = "bold", size = 10.5),
    legend.key.size = unit(3.5, "mm"),
    aspect.ratio = 1,
    plot.margin = margin(t = 8, r = 10, b = 8, l = 8)
  ) +
  labs(
    title = "PJI Tissue vs. Blood: Differentially Expressed Genes",
    x = expression(bold(log[2] ~ "(Fold Change)")),
    y = expression(bold(-log[10] ~ "(Adjusted p-value)"))
  )

ggsave(file.path("figures", "Figure_1B_Volcano_Plot_Labeled.png"), plot = volcano_plot_labeled, width = 6.0, height = 6.0, dpi = 300, bg = "white")

# -----------------------------------------------------------------------------
# PANEL C: PATHWAY ENRICHMENT BAR CHART
# -----------------------------------------------------------------------------
up_genes <- na.omit(res_df$gene[res_df$padj < 0.05 & res_df$log2FoldChange > 1])

ego_tissue <- enrichGO(
  gene = up_genes, 
  OrgDb = org.Hs.eg.db, 
  keyType = "SYMBOL",
  ont = "BP", 
  pAdjustMethod = "BH", 
  pvalueCutoff = 0.05
)
ego_tissue_simp <- simplify(ego_tissue)

ego_df <- as.data.frame(ego_tissue_simp)
top_pathways <- head(ego_df[order(ego_df$p.adjust), ], 10)
top_pathways$neg_log_padj <- -log10(top_pathways$p.adjust)
top_pathways$Description <- factor(top_pathways$Description, levels = rev(top_pathways$Description))

enrichment_plot_minimal <- ggplot(top_pathways, aes(x = neg_log_padj, y = Description)) +
  geom_bar(stat = "identity", fill = comp_cols["Tissue"], color = "#222222", linewidth = 0.5, width = 0.72) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "#444444", linewidth = 0.6) +
  theme_classic(base_size = 11) +
  theme(
    panel.grid.major.x = element_line(color = "#EBEBEB", linewidth = 0.4),
    panel.grid.major.y = element_blank(),
    axis.line = element_line(color = "#222222", linewidth = 0.6),
    axis.ticks = element_line(color = "#222222", linewidth = 0.5),
    axis.text.y = element_text(color = "#222222", face = "bold", size = 10),
    axis.text.x = element_text(color = "#222222", face = "bold", size = 10),
    axis.title.x = element_text(face = "bold", size = 11, margin = margin(t = 6)),
    axis.title.y = element_blank(),
    plot.title = element_text(face = "bold", size = 12.5, hjust = 0, margin = margin(b = 6)),
    plot.margin = margin(t = 8, r = 12, b = 8, l = 8)
  ) +
  labs(
    title = "Top Enriched Pathways in PJI Synovial Tissue",
    x = expression(bold(-log[10] ~ "(Adjusted p-value)"))
  )

ggsave(file.path("figures", "Figure_1C_Pathway_Enrichment_Solid.png"), plot = enrichment_plot_minimal, width = 6.2, height = 5.0, dpi = 300, bg = "white")

# -----------------------------------------------------------------------------
# PANEL D: BALANCED LIGAND / DRIVER HEATMAP (ComplexHeatmap)
# Refined to match Fig 1C GO terms and fix overlapping row titles
# -----------------------------------------------------------------------------
library(ComplexHeatmap)
library(circlize)

# 1. Realign modules directly to the top 10 GO terms from Figure 1C
meta_pathways <- list(
  "Chemotaxis & Migration" = c("chemotaxis", "cell chemotaxis", "leukocyte migration"),
  "Inflammatory Activation" = c("response to lipopolysaccharide", "regulation of inflammatory response", "myeloid leukocyte activation"),
  "Cytokine Signaling" = c("positive regulation of cytokine production", "cellular response to interleukin-1"),
  "Cellular Stress" = c("cellular response to biotic stimulus", "regulation of apoptotic signaling pathway")
)

gene_pathway_list <- list()
used_genes <- c()          
genes_per_group <- 5       

for (meta_name in names(meta_pathways)) {
  go_terms <- meta_pathways[[meta_name]]
  genes_raw <- unlist(strsplit(ego_df$geneID[ego_df$Description %in% go_terms], "/"))
  genes_unique <- unique(genes_raw)
  available_genes <- setdiff(genes_unique, used_genes)
  
  # Select tissue-induced activation drivers (log2FoldChange > 0)
  path_res <- res_df_sorted[res_df_sorted$gene %in% available_genes & res_df_sorted$log2FoldChange > 0, ]
  top_genes <- head(na.omit(path_res$gene), genes_per_group)
  
  if (length(top_genes) > 0) {
    gene_pathway_list[[meta_name]] <- data.frame(Gene = top_genes, Pathway = meta_name, stringsAsFactors = FALSE)
    used_genes <- c(used_genes, top_genes) 
  }
}

gene_pathway_df <- do.call(rbind, gene_pathway_list)
valid_genes <- intersect(gene_pathway_df$Gene, rownames(assay(rld)))
gene_pathway_df <- gene_pathway_df[gene_pathway_df$Gene %in% valid_genes, ]

mat <- assay(rld)[gene_pathway_df$Gene, ]
mat_scaled <- t(scale(t(mat)))
mat_scaled[is.nan(mat_scaled)] <- 0

# 2. Match sample columns reliably and clean up display names
sample_order <- colnames(mat_scaled)[order(
  grepl("Tissue", colnames(mat_scaled), ignore.case = TRUE),
  colnames(mat_scaled)
)]
mat_scaled_ordered <- mat_scaled[, sample_order]

# Clean column names for the plot (change "Pt-2-Blood" to just "Pt 2")
clean_colnames <- gsub("[-_]Blood|[-_]Tissue", "", colnames(mat_scaled_ordered))
clean_colnames <- gsub("[-_]", " ", clean_colnames)
colnames(mat_scaled_ordered) <- clean_colnames

# 3. Define a cohesive professional palette for the pathway modules
module_palette <- c(
  "Chemotaxis & Migration"  = "#3B4992",
  "Inflammatory Activation" = "#EE0000",
  "Cytokine Signaling"      = "#008B45",
  "Cellular Stress"         = "#631879"
)

# 4. Build Annotations
col_annot <- HeatmapAnnotation(
  Compartment = factor(
    ifelse(grepl("Tissue", sample_order, ignore.case = TRUE), "Tissue", "Blood"), 
    levels = c("Blood", "Tissue")
  ),
  Patient = factor(clean_colnames, levels = c("Pt 2", "Pt 3")),
  col = list(
    Compartment = comp_cols,
    Patient = c("Pt 2" = "#7F7F7F", "Pt 3" = "#333333")
  ),
  show_annotation_name = FALSE,
  simple_anno_size = unit(3.5, "mm"),
  annotation_legend_param = list(
    title_gp = gpar(fontsize = 10, fontface = "bold"),
    labels_gp = gpar(fontsize = 9, fontface = "bold")
  )
)

row_annot <- rowAnnotation(
  Module = factor(gene_pathway_df$Pathway, levels = names(meta_pathways)),
  col = list(Module = module_palette),
  show_annotation_name = FALSE,
  simple_anno_size = unit(3.5, "mm"),
  annotation_legend_param = list(
    title_gp = gpar(fontsize = 10, fontface = "bold"),
    labels_gp = gpar(fontsize = 9, fontface = "bold")
  )
)

ht_col_fun <- colorRamp2(c(-2, 0, 2), c(unname(comp_cols["Blood"]), "#F7F7F7", unname(comp_cols["Tissue"])))

# 5. Render Heatmap (Overlap fixed by suppressing row_title)
ht_drivers <- Heatmap(
  mat_scaled_ordered,
  name = "Z-Score",
  col = ht_col_fun,
  rect_gp = gpar(col = "white", lwd = 1.2),
  top_annotation = col_annot,
  left_annotation = row_annot,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_split = factor(gene_pathway_df$Pathway, levels = names(meta_pathways)),
  column_split = factor(
    ifelse(grepl("Tissue", sample_order, ignore.case = TRUE), "Tissue", "Blood"), 
    levels = c("Blood", "Tissue")
  ),
  row_title = NULL, # Removes the overlapping vertical text; relies on the rowAnnotation legend instead
  column_names_rot = 0,
  column_names_centered = TRUE,
  row_names_gp = gpar(fontsize = 9, fontface = "bold"),
  column_names_gp = gpar(fontsize = 9.5, fontface = "bold"),
  column_title_gp = gpar(fontsize = 11, fontface = "bold"),
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = 10, fontface = "bold"),
    labels_gp = gpar(fontsize = 8.5),
    legend_height = unit(3.5, "cm")
  )
)

png(file.path("figures", "Figure_1D_Balanced_Pathway_Heatmap.png"), width = 6.8, height = 7.0, units = "in", res = 300)
draw(ht_drivers, padding = unit(c(3, 3, 3, 3), "mm"))
dev.off()



# =============================================================================
# FIGURE 2: SPACED UMAPS WITH NO TITLES AND WHITE-BORDER LABELS
# Streamlined layout with white-border cell type annotations and jewel donor tones
# =============================================================================
library(Seurat)
library(harmony)
library(ggplot2)
library(patchwork)
library(dplyr)
library(ggrepel) # Required for the robust labeling

# Ensure data is subsetted correctly to paired samples and factors are correct
pji_seurat <- subset(pji_seurat, subset = Sample_name %in% c("Pt_2", "Pt_3") & labels %in% c("Neutrophils", "Monocytes", "NK Cells", "T Cells"))
pji_seurat$Sample_name <- factor(pji_seurat$Sample_name, levels = c("Pt_2", "Pt_3"))
pji_seurat$Compartment <- factor(pji_seurat$Compartment, levels = c("Blood", "Tissue"))
pji_seurat$labels <- factor(pji_seurat$labels)

# -----------------------------------------------------------------------------
# 1. INTEGRATION & SPACED UMAP EMBEDDING
# -----------------------------------------------------------------------------
pji_seurat <- FindVariableFeatures(pji_seurat, selection.method = "vst", nfeatures = 2000)
pji_seurat <- ScaleData(pji_seurat)
pji_seurat <- RunPCA(pji_seurat, verbose = FALSE)

pji_seurat <- RunHarmony(pji_seurat, group.by.vars = "Sample_name", plot_convergence = FALSE)

pji_seurat <- FindNeighbors(pji_seurat, reduction = "harmony", dims = 1:30)
pji_seurat <- FindClusters(pji_seurat, resolution = 0.5)

pji_seurat <- RunUMAP(
  pji_seurat, 
  reduction = "harmony", 
  dims = 1:30, 
  min.dist = 0.45,  # Separates sub-clusters and isolates the islands
  spread = 1.3,     # Expands the overall canvas space
  seed.use = 42
)

Idents(pji_seurat) <- "labels"

# -----------------------------------------------------------------------------
# 2. DESIGN & PALETTE SPECS (Streamlined without titles)
# -----------------------------------------------------------------------------
umap_theme_spaced <- theme_classic(base_size = 12) +
  theme(
    axis.line = element_line(color = "#222222", linewidth = 0.8),
    axis.ticks = element_line(color = "#222222", linewidth = 0.8),
    axis.text = element_text(color = "#222222", face = "bold", size = 10.5),
    axis.title = element_text(face = "bold", size = 12),
    plot.title = element_blank(), # COMPLETELY REMOVES PANEL TITLES
    legend.position = "right",
    legend.text = element_text(face = "bold", size = 10),
    legend.title = element_text(face = "bold", size = 11),
    panel.grid.major = element_line(color = "#EBEBEB", linewidth = 0.4),
    panel.border = element_rect(color = "#222222", fill = NA, linewidth = 0.8),
    aspect.ratio = 1,
    plot.margin = margin(t = 12, r = 10, b = 10, l = 10)
  )

# Colors
celltype_cols <- c(
  "Neutrophils" = "#7CAE00", 
  "Monocytes"   = "#F8766D", 
  "T Cells"     = "#C77CFF", 
  "NK Cells"    = "#00BFC4"
)

pt_cols_v3 <- c(
  "Pt_2" = "#FF6B4A", # Vivid Coral/Orange
  "Pt_3" = "#2E2B5F"  # Deep Indigo/Navy
)

# -----------------------------------------------------------------------------
# 3. GENERATE PANELS (A, B, C)
# -----------------------------------------------------------------------------
# -----------------------------------------------------------------------------
# INDIVIDUAL PANEL EXPORTS: FIGURE 2A, 2B, 2C
# Features: No titles, white-halo text (Panel A), and square aspect ratios
# -----------------------------------------------------------------------------
library(ggplot2)
library(ggrepel)
library(dplyr)
library(Seurat)

# 1. Compute cluster centers for Panel A labels
lbl_data <- as.data.frame(Embeddings(pji_seurat, reduction = "umap"))
colnames(lbl_data)[1:2] <- c("UMAP_1", "UMAP_2")
lbl_data$label <- pji_seurat$labels

lbl_data <- lbl_data %>%
  group_by(label) %>%
  summarize(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2))

# 2. Render Panel A: Cellular Landscape
umap_celltypes <- DimPlot(
  pji_seurat, 
  reduction = "umap", 
  group.by = "labels", 
  cols = celltype_cols,
  pt.size = 0.35, 
  label = FALSE
) +
  umap_theme_spaced +
  labs(x = "UMAP 1", y = "UMAP 2") +
  theme(legend.position = "none") + 
  geom_text_repel(
    data = lbl_data,
    aes(x = UMAP_1, y = UMAP_2, label = label),
    fontface = "bold",
    size = 4.5,
    color = "#222222",
    bg.color = "white",     # White halo
    bg.r = 0.15,            # Halo thickness
    box.padding = 0.5,
    segment.color = "transparent" 
  )

# 3. Render Panel B: Compartment Origin
umap_compartment <- DimPlot(
  pji_seurat, 
  reduction = "umap", 
  group.by = "Compartment", 
  cols = comp_cols,
  pt.size = 0.35
) +
  umap_theme_spaced +
  labs(x = "UMAP 1", y = "UMAP 2", color = "Compartment")

# 4. Render Panel C: Donor Integration
umap_patient <- DimPlot(
  pji_seurat, 
  reduction = "umap", 
  group.by = "Sample_name", 
  cols = pt_cols_v3,
  pt.size = 0.35
) +
  umap_theme_spaced +
  labs(x = "UMAP 1", y = "UMAP 2", color = "Donor")

# -----------------------------------------------------------------------------
# 5. INDIVIDUAL EXPORTS
# -----------------------------------------------------------------------------
# Export Panel A
ggsave(file.path("figures", "Figure_2A_Cellular_Landscape.png"), plot = umap_celltypes, width = 5.2, height = 4.8, dpi = 300, bg = "white")
ggsave(file.path("figures", "Figure_2A_Cellular_Landscape.svg"), plot = umap_celltypes, width = 5.2, height = 4.8, device = "svg", bg = "white")

# Export Panel B
ggsave(file.path("figures", "Figure_2B_Compartment.png"), plot = umap_compartment, width = 6.0, height = 4.8, dpi = 300, bg = "white")
ggsave(file.path("figures", "Figure_2B_Compartment.svg"), plot = umap_compartment, width = 6.0, height = 4.8, device = "svg", bg = "white")

# Export Panel C
ggsave(file.path("figures", "Figure_2C_Patient_Origin.png"), plot = umap_patient, width = 6.0, height = 4.8, dpi = 300, bg = "white")
ggsave(file.path("figures", "Figure_2C_Patient_Origin.svg"), plot = umap_patient, width = 6.0, height = 4.8, device = "svg", bg = "white")
# -----------------------------------------------------------------------------
# 4. PANEL D: CELLULAR COMPOSITION BAR CHART
# -----------------------------------------------------------------------------
# Calculate cell type proportions within each compartment
prop_df <- pji_seurat@meta.data %>%
  group_by(Compartment, labels) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Compartment) %>%
  mutate(percentage = count / sum(count) * 100) %>%
  ungroup()

# -----------------------------------------------------------------------------
# 4. PANEL D: CELLULAR COMPOSITION BAR CHART (Square, Right Y-Axis, Horizontal X)
# -----------------------------------------------------------------------------
library(ggplot2)
library(dplyr)
library(tidyr)

# Calculate cell type proportions within each compartment
prop_df <- pji_seurat@meta.data %>%
  group_by(Compartment, labels) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Compartment) %>%
  mutate(percentage = count / sum(count) * 100) %>%
  ungroup()

# Generate publication-ready square bar chart
cell_prop_plot <- ggplot(prop_df, aes(x = labels, y = percentage, fill = Compartment)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), color = "#222222", linewidth = 0.6, width = 0.7) +
  scale_fill_manual(values = comp_cols) +
  scale_y_continuous(position = "right") + # Shifts the y-axis and ticks to the right side
  theme_classic(base_size = 12) +
  theme(
    panel.grid.major.y = element_line(color = "#EBEBEB", linewidth = 0.4),
    panel.grid.major.x = element_blank(),
    panel.border = element_rect(color = "#222222", fill = NA, linewidth = 0.8),
    axis.line = element_blank(),
    # X-axis text horizontal (angle = 0), centered (hjust = 0.5), and scaled down to prevent overlap
    axis.text.x = element_text(angle = 0, hjust = 0.5, color = "#222222", face = "bold", size = 11),
    axis.text.y.right = element_text(color = "#222222", face = "bold", size = 10.5),
    axis.title.x = element_blank(),
    # Target the right y-axis title specifically and add margin padding to the left (l = 8)
    axis.title.y.right = element_text(face = "bold", size = 11.5, margin = margin(l = 8)),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 13, margin = margin(b = 10)),
    legend.position = "top",
    legend.justification = "left",
    legend.title = element_blank(),
    legend.text = element_text(face = "bold", size = 10.5),
    legend.key.size = unit(3.5, "mm"),
    aspect.ratio = 1, # Forces the internal plot panel to be perfectly square
    plot.margin = margin(t = 6, r = 10, b = 6, l = 6)
  ) +
  labs(
    title = "Cellular Composition",
    y = "Proportion of Compartment (%)"
  )

print(cell_prop_plot)

# Export Square Composition Plot 
ggsave(file.path("figures", "Figure_2D_Cell_Composition_BarPlot.png"), plot = cell_prop_plot, width = 5.0, height = 5.4, dpi = 300, bg = "white")
ggsave(file.path("figures", "Figure_2D_Cell_Composition_BarPlot.svg"), plot = cell_prop_plot, width = 5.0, height = 5.4, device = "svg", bg = "white")
# -----------------------------------------------------------------------------
# 5. CONTINGENCY TABLE EXPORT FOR CELL COUNTS
# -----------------------------------------------------------------------------
# Generate the cross-tabulation table of absolute cell counts
cell_count_table <- pji_seurat@meta.data %>%
  group_by(labels, Compartment, Sample_name) %>%
  summarise(Cell_Count = n(), .groups = "drop") %>%
  pivot_wider(names_from = Sample_name, values_from = Cell_Count, values_fill = 0) %>%
  arrange(Compartment, labels)

print(cell_count_table)
write.csv(cell_count_table, file.path("tables", "Figure_2_Cell_Counts_by_Patient_and_Compartment.csv"), row.names = FALSE)

# =============================================================================
# INJECT FINE LABELS INTO SEURAT METADATA
# =============================================================================
library(dplyr)
library(Seurat)

base_dir <- "data/"

# Function to read fine labels and match the Seurat object's double-prefixed cell IDs
load_fine_meta <- function(filename, prefix) {
  df <- read.csv(paste0(base_dir, filename), row.names = 1, check.names = FALSE)
  labels <- df[, ncol(df), drop = FALSE]
  colnames(labels) <- "fine_labels"
  rownames(labels) <- paste0(prefix, rownames(labels))
  return(labels)
}

# Load the 4 matched sample fine annotation tables
f_b2 <- load_fine_meta("PJI2B_fine.csv", "B_Pt_2_")
f_b5 <- load_fine_meta("PJI5B_fine.csv", "B_Pt_3_")
f_t2 <- load_fine_meta("PJI2T_fine.csv", "T_Pt_2_")
f_t5 <- load_fine_meta("PJI5T_fine.csv", "T_Pt_3_")

# Bind and assign directly to Seurat metadata
all_fine_df <- rbind(f_b2, f_b5, f_t2, f_t5)
pji_seurat <- AddMetaData(pji_seurat, metadata = all_fine_df)

# Confirm injection
cat("Total fine labels successfully added:", sum(!is.na(pji_seurat$fine_labels)), "\n")


library(dplyr)

# Define the base directory
base_dir <- "data"

# Function to read, merge, pool, and calculate percentages for a given set of samples
process_pooled_samples <- function(samples) {
  merged_list <- list()
  
  for (sample in samples) {
    main_path <- file.path(base_dir, paste0(sample, "_main.csv"))
    fine_path <- file.path(base_dir, paste0(sample, "_fine.csv"))
    
    # Read and clean main labels
    df_main <- read.csv(main_path)
    df_main <- df_main[, c(1, ncol(df_main))]
    colnames(df_main) <- c("Barcode", "Main_Label")
    
    # Read and clean fine labels
    df_fine <- read.csv(fine_path)
    df_fine <- df_fine[, c(1, ncol(df_fine))]
    colnames(df_fine) <- c("Barcode", "Fine_Label")
    
    # Merge and store
    df_merged <- inner_join(df_main, df_fine, by = "Barcode")
    merged_list[[sample]] <- df_merged
  }
  
  # Combine all samples into one pooled dataframe
  pooled_df <- bind_rows(merged_list)
  
  # Calculate fine label percentages within each main label
  summary_table <- pooled_df %>%
    group_by(Main_Label, Fine_Label) %>%
    summarise(Count = n(), .groups = 'drop') %>%
    group_by(Main_Label) %>%
    mutate(Percentage = round((Count / sum(Count)) * 100, 2)) %>%
    arrange(Main_Label, desc(Percentage))
  
  return(summary_table)
}

# Define the sample groupings
blood_samples <- c("PJI1B", "PJI2B", "PJI5B")
tissue_samples <- c("PJI2T", "PJI5T")

# Generate the summary tables
blood_table <- process_pooled_samples(blood_samples)
tissue_table <- process_pooled_samples(tissue_samples)

# Print tables to the console
cat("\n--- POOLED BLOOD SAMPLES ---\n")
print(as.data.frame(blood_table), row.names = FALSE)

cat("\n--- POOLED TISSUE SAMPLES ---\n")
print(as.data.frame(tissue_table), row.names = FALSE)

# Save tables as CSV files for easy viewing in Excel
write.csv(blood_table, file.path("tables", "Pooled_Blood_Composition.csv"), row.names = FALSE)
write.csv(tissue_table, file.path("tables", "Pooled_Tissue_Composition.csv"), row.names = FALSE)

library(tidyverse)
library(Seurat)
library(scales)
library(patchwork)

# -----------------------------------------------------------------------------
# 1. PREPARE SUBTYPE BREAKDOWN FOR EACH MAIN CELL TYPE
# -----------------------------------------------------------------------------
main_lineages <- unique(pji_seurat@meta.data$labels)
main_lineages <- main_lineages[!is.na(main_lineages)]

plot_list <- list()

for (lineage in main_lineages) {
  
  # Filter cells for the specific main lineage
  df_sub <- pji_seurat@meta.data %>%
    filter(labels == lineage) %>%
    mutate(fine = ifelse(is.na(fine_labels), "Unassigned", fine_labels)) %>%
    # Use explicit group_by + summarise to avoid plyr::count namespace masking
    group_by(fine) %>%
    summarise(count = n(), .groups = "drop") %>%
    mutate(
      pct = (count / sum(count)) * 100,
      # Collapse subtypes < 1.5% into "Other"
      fine_collapsed = ifelse(pct < 1.5, "Other", fine)
    ) %>%
    group_by(fine_collapsed) %>%
    summarise(count = sum(count), pct = sum(pct), .groups = "drop") %>%
    arrange(desc(pct))
  
  # Ensure "Other" appears last in factor levels if present
  if ("Other" %in% df_sub$fine_collapsed) {
    ordered_levels <- c(setdiff(df_sub$fine_collapsed, "Other"), "Other")
  } else {
    ordered_levels <- df_sub$fine_collapsed
  }
  df_sub$fine_collapsed <- factor(df_sub$fine_collapsed, levels = ordered_levels)
  
  # Build clean legend labels with percentages
  df_sub <- df_sub %>%
    mutate(legend_label = paste0(gsub("_", " ", fine_collapsed), " (", round(pct, 1), "%)"))
  
  # ---------------------------------------------------------------------------
  # 2. GENERATE DONUT / PIE CHART
  # ---------------------------------------------------------------------------
  p <- ggplot(df_sub, aes(x = 2, y = pct, fill = fine_collapsed)) +
    geom_bar(stat = "identity", width = 1, color = "white", linewidth = 0.5) +
    coord_polar(theta = "y", start = 0) +
    xlim(0.5, 2.5) + # Donut format (use xlim(0, 2) if you want a solid pie)
    scale_fill_discrete(labels = df_sub$legend_label) +
    theme_void(base_size = 12) +
    labs(
      title = paste0(lineage, " Composition"),
      subtitle = paste0("Total cells: ", comma(sum(df_sub$count))),
      fill = "Fine Subtype"
    ) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray30", margin = margin(b = 8)),
      legend.position = "right",
      legend.text = element_text(size = 9),
      legend.title = element_text(face = "bold", size = 10)
    )
  
  # Save individual chart
  clean_name <- gsub("[^A-Za-z0-9]", "_", lineage)
  ggsave(paste0("figures/Pie_Chart_", clean_name, ".png"), plot = p, width = 7, height = 4.5, dpi = 300, bg = "white")
  
  plot_list[[lineage]] <- p
}

# -----------------------------------------------------------------------------
# 3. COMBINE ALL 5 INTO A SINGLE MULTI-PANEL FIGURE
# -----------------------------------------------------------------------------
combined_pies <- wrap_plots(plot_list, ncol = 3)
ggsave(file.path("figures", "Figure_Supplemental_Fine_Subtypes_All_Lineages.png"), 
       plot = combined_pies, width = 18, height = 10, dpi = 300, bg = "white")

print("Generated pie charts for all lineages successfully!")

# Save harmonized, fine-annotated Seurat object for downstream scripts (02, 04, 05)
saveRDS(pji_seurat, file = file.path("intermediates", "pji_seurat_harmonized.rds"))
cat("Saved intermediates/pji_seurat_harmonized.rds\n")
