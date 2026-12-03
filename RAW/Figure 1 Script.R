# =============================================================================
# FIGURE 1: GLOBAL PSEUDOBULK DIFFERENTIAL EXPRESSION PIPELINE
# =============================================================================
library(Seurat)
library(DESeq2)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(clusterProfiler)
library(org.Hs.eg.db)
library(Matrix)

# -----------------------------------------------------------------------------
# 1. DATA LOAD & SEURAT SETUP
# -----------------------------------------------------------------------------
label_map <- c(
  "Monocyte"     = "Monocytes",
  "Neutrophils"  = "Neutrophils",
  "NK_cell"      = "NK Cells",
  "Other"        = "Unclassified",
  "T_cells"      = "T Cells"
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

# Load Samples
b1 <- load_sample(paste0(base_dir, "PJI 1 Blood.h5"), paste0(base_dir, "PJI1B_main.csv"), "Pt_1")
b2 <- load_sample(paste0(base_dir, "PJI 2 Blood.h5"), paste0(base_dir, "PJI2B_main.csv"), "Pt_2")
b5 <- load_sample(paste0(base_dir, "PJI 5 Blood.h5"), paste0(base_dir, "PJI5B_main.csv"), "Pt_3")
t2 <- load_sample(paste0(base_dir, "PJI 2 Tissue.h5"), paste0(base_dir, "PJI2T_main.csv"), "Pt_2")
t5 <- load_sample(paste0(base_dir, "PJI 5 Tissue.h5"), paste0(base_dir, "PJI5T_main.csv"), "Pt_3")

# Recreate Pooled Variables & Add Compartment Labels
counts_blood <- cbind(b1$counts, b2$counts, b5$counts)
meta_blood <- rbind(b1$meta, b2$meta, b5$meta)
meta_blood$Compartment <- "Blood"
colnames(counts_blood) <- paste0("B_", colnames(counts_blood))
rownames(meta_blood) <- paste0("B_", rownames(meta_blood))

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

# -----------------------------------------------------------------------------
# 2. PSEUDOBULK DESEQ2 ANALYSIS
# -----------------------------------------------------------------------------
pji_seurat$Sample_ID <- paste0(pji_seurat$Sample_name, "_", pji_seurat$Compartment)
pseudo_counts <- AggregateExpression(pji_seurat, group.by = "Sample_ID", assays = "RNA", return.seurat = FALSE)$RNA

pseudo_meta <- data.frame(
  Sample_ID = colnames(pseudo_counts),
  Compartment = ifelse(grepl("Tissue", colnames(pseudo_counts)), "Tissue", "Blood"),
  Patient = gsub("_.*", "", colnames(pseudo_counts))
)
rownames(pseudo_meta) <- pseudo_meta$Sample_ID
pseudo_meta$Compartment <- factor(pseudo_meta$Compartment, levels = c("Blood", "Tissue"))

# Run DESeq2 and compute Variance Stabilized Data (Needed for PCA/Heatmap)
dds <- DESeqDataSetFromMatrix(countData = pseudo_counts, colData = pseudo_meta, design = ~ Compartment)
dds <- DESeq(dds)
rld <- vst(dds, blind = FALSE)

# Extract and Sort Results
res <- results(dds, contrast = c("Compartment", "Tissue", "Blood"))
res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)
res_df_sorted <- res_df[order(res_df$padj), ]

# -----------------------------------------------------------------------------
# PANEL A: PSEUDOBULK PCA PLOT
# -----------------------------------------------------------------------------
pca_data <- plotPCA(rld, intgroup = c("Compartment", "Patient"), returnData = TRUE)
percentVar <- round(100 * attr(pca_data, "percentVar"))
pca_data$Patient_Num <- ifelse(grepl("1", pca_data$name), "1",
                               ifelse(grepl("2", pca_data$name), "2", "3"))

pca_plot_clean <- ggplot(pca_data, aes(x = PC1, y = PC2, color = Compartment)) +
  geom_point(aes(shape = Patient_Num), size = 6, 
             position = position_jitter(width = 2, height = 2, seed = 42)) +
  scale_shape_manual(values = c("1" = "1", "2" = "2", "3" = "3")) +
  theme_classic() +
  scale_color_manual(values = c("Blood" = "blue", "Tissue" = "red")) +
  labs(title = "Pseudobulk PCA: PJI Tissue vs. Blood",
       x = paste0("PC1: ", percentVar[1], "% variance"),
       y = paste0("PC2: ", percentVar[2], "% variance"),
       color = "Compartment", shape = "Patient") +
  theme(legend.position = "right",
        axis.text = element_text(size = 12),
        axis.title = element_text(size = 14))

ggsave("Figure_1A_PCA_Final.png", plot = pca_plot_clean, width = 7, height = 5, dpi = 300)

# -----------------------------------------------------------------------------
# PANEL B: DESEQ2 VOLCANO PLOT
# -----------------------------------------------------------------------------
# 1. Clean the dataframe by removing DESeq2's 'NA' artifacts
res_df_clean <- res_df[!is.na(res_df$padj), ]

# 2. Cap infinite p-values (exactly 0) to a very small number
res_df_clean$padj[res_df_clean$padj == 0] <- 1e-320

# 3. Create classification columns for color mapping
res_df_clean$Significance <- "Not Significant"
res_df_clean$Significance[res_df_clean$log2FoldChange > 1 & res_df_clean$padj < 0.05] <- "Upregulated in Tissue"
res_df_clean$Significance[res_df_clean$log2FoldChange < -1 & res_df_clean$padj < 0.05] <- "Upregulated in Blood"
res_df_clean$Significance <- factor(res_df_clean$Significance, 
                                    levels = c("Upregulated in Tissue", "Upregulated in Blood", "Not Significant"))

# 4. Calculate a composite Volcano Score (Significance x Magnitude)
res_df_clean$volcano_score <- -log10(res_df_clean$padj) * abs(res_df_clean$log2FoldChange)

tissue_sig <- res_df_clean[res_df_clean$Significance == "Upregulated in Tissue", ]
blood_sig <- res_df_clean[res_df_clean$Significance == "Upregulated in Blood", ]

# Order by the highest composite score to grab the top-right and top-left corners
top_tissue_genes <- head(tissue_sig[order(-tissue_sig$volcano_score), "gene"], 15)
top_blood_genes <- head(blood_sig[order(-blood_sig$volcano_score), "gene"], 15)
genes_to_label <- c(top_tissue_genes, top_blood_genes)

# Create the specific labeling column
res_df_clean$delabel <- ifelse(res_df_clean$gene %in% genes_to_label, res_df_clean$gene, NA)

# 5. Build the fully labeled, publication-ready plot
volcano_plot_labeled <- ggplot(res_df_clean, aes(x = log2FoldChange, y = -log10(padj), color = Significance, label = delabel)) +
  
  geom_point(alpha = 0.8, size = 1.5, stroke = 0) +
  
  scale_color_manual(values = c("Upregulated in Tissue" = "#cc0000", 
                                "Upregulated in Blood" = "blue", 
                                "Not Significant" = "gray75")) +
  
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black", linewidth = 0.6) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black", linewidth = 0.6) +
  
  # Restore the high-quality ggrepel labeling with text borders
  geom_text_repel(size = 4, 
                  max.overlaps = Inf, 
                  fontface = "bold", 
                  box.padding = 1.0,      
                  point.padding = 0.5,    
                  segment.color = 'grey50',
                  bg.color = "white",     
                  bg.r = 0.15,             
                  show.legend = FALSE) +
  
  theme_classic(base_size = 14) +
  
  labs(title = "PJI Tissue vs. Blood: Volcano Plot",
       x = expression(paste("log"[2], "(Fold Change)")),
       y = expression(paste("-log"[10], "(Adjusted p-value)"))) +
  
  theme(plot.title = element_text(face = "bold", hjust = 0, size = 16, margin = margin(b = 15)),
        legend.position = "bottom", 
        legend.title = element_blank(),
        legend.text = element_text(size = 12), 
        axis.text = element_text(color = "black", size = 12),
        axis.title = element_text(face = "bold"),
        axis.line = element_line(linewidth = 0.8, color = "black"),
        axis.ticks = element_line(linewidth = 0.8, color = "black"))

print(volcano_plot_labeled)
ggsave("Figure_1B_Volcano_Plot_Labeled.png", plot = volcano_plot_labeled, width = 9, height = 7, dpi = 300, bg = "white")

# -----------------------------------------------------------------------------
# PANEL C: PATHWAY ENRICHMENT BAR CHART
# -----------------------------------------------------------------------------
up_genes <- na.omit(res_df$gene[res_df$padj < 0.05 & res_df$log2FoldChange > 1])

ego_tissue <- enrichGO(gene = up_genes, OrgDb = org.Hs.eg.db, keyType = "SYMBOL",
                       ont = "BP", pAdjustMethod = "BH", pvalueCutoff = 0.05)
ego_tissue_simp <- simplify(ego_tissue)

ego_df <- as.data.frame(ego_tissue_simp)
top_pathways <- head(ego_df[order(ego_df$p.adjust), ], 10)
top_pathways$neg_log_padj <- -log10(top_pathways$p.adjust)
top_pathways$Description <- factor(top_pathways$Description, levels = rev(top_pathways$Description))

enrichment_plot_minimal <- ggplot(top_pathways, aes(x = neg_log_padj, y = Description)) +
  geom_bar(stat = "identity", fill = "#cc0000", color = "black", linewidth = 0.6, width = 0.7) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", color = "gray30", linewidth = 0.8) +
  theme_classic(base_size = 14) +
  labs(title = "Top Enriched Pathways in PJI Tissue",
       x = expression(paste("-log"[10], "(Adjusted p-value)")), y = NULL) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 16, margin = margin(b = 15)),
        axis.text.y = element_text(color = "black", size = 12, lineheight = 0.8),
        axis.text.x = element_text(color = "black", size = 12),
        axis.title.x = element_text(face = "bold", margin = margin(t = 10)),
        axis.line = element_line(linewidth = 0.8, color = "black"),
        axis.ticks = element_line(linewidth = 0.8, color = "black"))

ggsave("Figure_1C_Pathway_Enrichment_Solid.png", plot = enrichment_plot_minimal, width = 5, height = 5, dpi = 300, bg = "white")

# -----------------------------------------------------------------------------
# PANEL D: BALANCED LIGAND HEATMAP
# -----------------------------------------------------------------------------
meta_pathways <- list(
  "Chemotaxis" = c("chemotaxis", "cell chemotaxis"),
  "ECM & Adhesion" = c("extracellular matrix organization", "positive regulation of cell adhesion", "cell-substrate adhesion"),
  "Wounding & Angiogenesis" = c("response to wounding", "regulation of angiogenesis"),
  "Inflammatory Response" = c("response to lipopolysaccharide")
)

gene_pathway_list <- list()
used_genes <- c()          
genes_per_group <- 5       

for(meta_name in names(meta_pathways)) {
  go_terms <- meta_pathways[[meta_name]]
  genes_raw <- unlist(strsplit(ego_df$geneID[ego_df$Description %in% go_terms], "/"))
  genes_unique <- unique(genes_raw)
  available_genes <- setdiff(genes_unique, used_genes)
  
  path_res <- res_df_sorted[res_df_sorted$gene %in% available_genes, ]
  top_genes <- head(na.omit(path_res$gene), genes_per_group)
  
  if(length(top_genes) > 0) {
    gene_pathway_list[[meta_name]] <- data.frame(Gene = top_genes, Pathway = meta_name, stringsAsFactors = FALSE)
    used_genes <- c(used_genes, top_genes) 
  }
}

gene_pathway_df <- do.call(rbind, gene_pathway_list)
valid_genes <- intersect(gene_pathway_df$Gene, rownames(assay(rld)))
gene_pathway_df <- gene_pathway_df[gene_pathway_df$Gene %in% valid_genes, ]

mat <- assay(rld)[gene_pathway_df$Gene, ]
mat_scaled <- t(scale(t(mat)))

blood_cols <- grep("Blood", colnames(mat_scaled), value = TRUE)
tissue_cols <- grep("Tissue", colnames(mat_scaled), value = TRUE)
mat_scaled_ordered <- mat_scaled[, c(blood_cols, tissue_cols)]

anno_col <- data.frame(Compartment = colData(rld)$Compartment)
rownames(anno_col) <- colnames(rld)
anno_row <- data.frame(Pathway = gene_pathway_df$Pathway)
rownames(anno_row) <- gene_pathway_df$Gene
anno_colors <- list(Compartment = c(Blood = "blue", Tissue = "red"))

pathway_counts <- table(factor(gene_pathway_df$Pathway, levels = unique(gene_pathway_df$Pathway)))
row_gaps <- cumsum(as.numeric(pathway_counts))[-length(pathway_counts)]

png("Figure_1D_Balanced_Pathway_Heatmap.png", width = 8, height = 7, units = "in", res = 300)
pheatmap(mat_scaled_ordered, 
         annotation_col = anno_col, 
         annotation_row = anno_row,
         annotation_colors = anno_colors,
         cluster_cols = FALSE,           
         cluster_rows = FALSE,           
         gaps_col = length(blood_cols),  
         gaps_row = row_gaps,            
         show_colnames = TRUE,
         fontsize_row = 11,      
         main = "Pathway Differential Gene Expression")
dev.off()


# -----------------------------------------------------------------------------
# 300 DPI PNG EXPORT BLOCK FOR FIGURE 1 PANELS
# -----------------------------------------------------------------------------

# Panel A: PCA Plot
ggsave("Figure_1A_PCA_Final.png", 
       plot = pca_plot_clean, 
       width = 7, height = 7, 
       dpi = 300, bg = "white")

# Panel B: Volcano Plot
ggsave("Figure_1B_Volcano_Plot_Labeled.png", 
       plot = volcano_plot_labeled, 
       width = 7, height = 7, 
       dpi = 300, bg = "white")

# Panel C: Pathway Enrichment Bar Chart
ggsave("Figure_1C_Pathway_Enrichment_Solid.png", 
       plot = enrichment_plot_minimal, 
       width = 7, height = 7, 
       dpi = 300, bg = "white")

# Panel D: Balanced Ligand Heatmap
png("Figure_1D_Balanced_Pathway_Heatmap.png", width = 7, height = 7, units = "in", res = 300)
pheatmap(mat_scaled_ordered, 
         annotation_col = anno_col, 
         annotation_row = anno_row,
         annotation_colors = anno_colors,
         cluster_cols = FALSE,           
         cluster_rows = FALSE,           
         gaps_col = length(blood_cols),  
         gaps_row = row_gaps,            
         show_colnames = TRUE,
         fontsize_row = 11,      
         main = "Top Compartmental Drivers by Biological Pathway")
dev.off()