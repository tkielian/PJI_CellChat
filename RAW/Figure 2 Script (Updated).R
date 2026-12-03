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

base_dir <- "I:/Zach's Lab Stuff (Migrated)/Experuments (Migrated)/X031 PJICranio scRNA-seq/Cell Annotation/"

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

ggsave("Figure_1A_PCA_Final.png", plot = pca_plot_clean, width = 5.5, height = 5.5, dpi = 300, bg = "white")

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

ggsave("Figure_1B_Volcano_Plot_Labeled.png", plot = volcano_plot_labeled, width = 6.0, height = 6.0, dpi = 300, bg = "white")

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

ggsave("Figure_1C_Pathway_Enrichment_Solid.png", plot = enrichment_plot_minimal, width = 6.2, height = 5.0, dpi = 300, bg = "white")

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

png("Figure_1D_Balanced_Pathway_Heatmap.png", width = 6.8, height = 7.0, units = "in", res = 300)
draw(ht_drivers, padding = unit(c(3, 3, 3, 3), "mm"))
dev.off()


