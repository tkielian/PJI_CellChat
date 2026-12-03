### FIGURE 1: DIFFERENTIAL EXPRESSION (SEURAT VALIDATION)
library(Seurat)
library(ggplot2)
library(ggrepel)

# Load the pooled blood and tissue CellChat objects
cellchat.blood <- readRDS("PJI_Blood_CellChat_v2.rds")
cellchat.tissue <- readRDS("PJI_Tissue_CellChat_v2.rds")
cellchat.merged <- readRDS("PJI_Merged_CellChat_v2.rds")

# 1. SETUP AND HELPER FUNCTION
library(Seurat)
library(Matrix)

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

# 2. LOAD RAW DATA
base_dir <- "I:/Zach's Lab Stuff (Migrated)/Experuments (Migrated)/X031 PJICranio scRNA-seq/Cell Annotation/"

b1 <- load_sample(paste0(base_dir, "PJI 1 Blood.h5"), paste0(base_dir, "PJI1B_main.csv"), "Pt_1")
b2 <- load_sample(paste0(base_dir, "PJI 2 Blood.h5"), paste0(base_dir, "PJI2B_main.csv"), "Pt_2")
b5 <- load_sample(paste0(base_dir, "PJI 5 Blood.h5"), paste0(base_dir, "PJI5B_main.csv"), "Pt_3")

t2 <- load_sample(paste0(base_dir, "PJI 2 Tissue.h5"), paste0(base_dir, "PJI2T_main.csv"), "Pt_2")
t5 <- load_sample(paste0(base_dir, "PJI 5 Tissue.h5"), paste0(base_dir, "PJI5T_main.csv"), "Pt_3")

# 3. RECREATE POOLED VARIABLES
counts_blood <- cbind(b1$counts, b2$counts, b5$counts)
meta_blood <- rbind(b1$meta, b2$meta, b5$meta)

counts_tissue <- cbind(t2$counts, t5$counts)
meta_tissue <- rbind(t2$meta, t5$meta)

# 1. Add Compartment labels to the metadata
meta_blood$Compartment <- "Blood"
meta_tissue$Compartment <- "Tissue"

# 2. Ensure cell barcodes are absolutely unique before combining
# (Prevents errors if Pt_2 blood and tissue shared any 10X barcodes)
counts_b_clean <- counts_blood
colnames(counts_b_clean) <- paste0("B_", colnames(counts_blood))
rownames(meta_blood) <- paste0("B_", rownames(meta_blood))

counts_t_clean <- counts_tissue
colnames(counts_t_clean) <- paste0("T_", colnames(counts_tissue))
rownames(meta_tissue) <- paste0("T_", rownames(meta_tissue))

# 3. Merge counts and metadata
merged_counts <- cbind(counts_b_clean, counts_t_clean)
merged_meta <- rbind(meta_blood, meta_tissue)

# Increase the future global limit to 4 GB to accommodate the merged dataset
options(future.globals.maxSize = 4000 * 1024^2)

# 4. Create and Normalize the Seurat object
pji_seurat <- CreateSeuratObject(counts = merged_counts, meta.data = merged_meta)
pji_seurat <- NormalizeData(pji_seurat, normalization.method = "LogNormalize", scale.factor = 10000)

# 5. Set active identity to compare Blood vs Tissue
Idents(pji_seurat) <- factor(pji_seurat$Compartment, levels = c("Blood", "Tissue"))

library(ggplot2)
library(ggrepel) # For non-overlapping text labels on the plot

# 1. Run unbiased global differential expression
# By removing the 'features' argument, Seurat tests every gene in the dataset
# We apply standard thresholds (logfc > 0.25, expressed in at least 10% of cells) to save time
global_markers <- FindMarkers(pji_seurat, 
                              ident.1 = "Tissue", 
                              ident.2 = "Blood", 
                              logfc.threshold = 0.25, 
                              min.pct = 0.1)

# 2. Sort the results by lowest adjusted p-value, then by highest fold change
global_markers <- global_markers[order(global_markers$p_val_adj, -abs(global_markers$avg_log2FC)), ]
global_markers$gene <- rownames(global_markers)

# 3. Print the Top 20 most significantly altered genes
message("Top 20 Unbiased Differentially Expressed Genes (Tissue vs Blood):")
print(head(global_markers, 20))

# 4. Prepare data for the Volcano Plot
# Categorize genes as Significantly Upregulated (Red) or Downregulated (Blue)
global_markers$diffexpressed <- "Not Significant"
global_markers$diffexpressed[global_markers$avg_log2FC > 1 & global_markers$p_val_adj < 0.05] <- "Upregulated in Tissue"
global_markers$diffexpressed[global_markers$avg_log2FC < -1 & global_markers$p_val_adj < 0.05] <- "Upregulated in Blood"

# Label only the top 15 most significant genes to keep the plot readable
top_genes <- head(global_markers$gene[global_markers$diffexpressed != "Not Significant"], 15)
global_markers$delabel <- ifelse(global_markers$gene %in% top_genes, global_markers$gene, NA)

# 5. Generate the Volcano Plot (Figure 1 Candidate)
# 1. Fix the infinite p-value bug
# Find the smallest p-value that isn't exactly zero
min_pval <- min(global_markers$p_val_adj[global_markers$p_val_adj > 0])

# Replace exactly 0 values with this tiny number
global_markers$p_val_adj[global_markers$p_val_adj == 0] <- min_pval

# 2. Re-evaluate the top genes for labeling (20 Upregulated and 20 Downregulated)
# Sort by highest fold change magnitude first to spread labels across the x-axis
global_markers <- global_markers[order(-abs(global_markers$avg_log2FC), global_markers$p_val_adj), ]

# Extract the top 20 genes for each compartment based on fold change
top_tissue_genes <- head(global_markers$gene[global_markers$diffexpressed == "Upregulated in Tissue"], 20)
top_blood_genes <- head(global_markers$gene[global_markers$diffexpressed == "Upregulated in Blood"], 20)

# Combine the lists and map them to the delabel column
genes_to_label <- c(top_tissue_genes, top_blood_genes)
global_markers$delabel <- ifelse(global_markers$gene %in% genes_to_label, global_markers$gene, NA)

# 3. Rerun the plot with black text borders
volcano_plot_fixed <- ggplot(data = global_markers, 
                             aes(x = avg_log2FC, y = -log10(p_val_adj), col = diffexpressed, label = delabel)) +
  geom_point(alpha = 0.8) + 
  geom_text_repel(size = 4, 
                  max.overlaps = Inf, 
                  fontface = "bold", 
                  box.padding = 1.0,      
                  point.padding = 0.5,    
                  force = 20,             
                  segment.color = 'grey50',
                  bg.color = "white",     # Adds a black border/outline to the text
                  bg.r = 0.1) +          # Controls the thickness of the border
  theme_classic() +
  scale_color_manual(values = c("grey", "blue", "red")) +
  geom_vline(xintercept = c(-1, 1), col = "black", linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), col = "black", linetype = "dashed") +
  labs(title = "Global Transcriptomic Shift in PJI Microenvironment",
       x = "Log2 Fold Change",
       y = "-Log10 Adjusted P-Value",
       color = "Expression Status") +
  theme(legend.position = "bottom")

print(volcano_plot_fixed)