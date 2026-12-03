# ===== Start of file: CellSpecificPseudobulk.R =====
# =============================================================================
# MULTI-LINEAGE PAIRED PSEUDOBULK DESeq2 PIPELINE (BLOOD VS TISSUE)
# Lineage Order Swapped: Monocytes (A), Neutrophils (B), NK Cells (C), T Cells (D)
# Typography Boost: Bold-Italic Gene Labels, Bolded Axis Titles & Numbers
# Layout: Publication-ready 2x2 Grid with White Halo Repelled Labels
# =============================================================================
library(Seurat)
library(DESeq2)
library(dplyr)
library(tibble)
library(ggplot2)
library(ggrepel)
library(patchwork)
library(Matrix)
library(cowplot)

# 1. Join layers for Seurat v5 assay compatibility
DefaultAssay(pji_seurat) <- "RNA"
if (inherits(pji_seurat[["RNA"]], "Assay5")) {
  pji_seurat[["RNA"]] <- JoinLayers(pji_seurat[["RNA"]])
}

# 2. Harmonize lineage and donor metadata columns
meta_all <- pji_seurat@meta.data

lineage_col <- if ("DotPlot_Lineage" %in% colnames(meta_all)) {
  "DotPlot_Lineage"
} else if ("labels" %in% colnames(meta_all)) {
  "labels"
} else if ("pruned.labels" %in% colnames(meta_all)) {
  "pruned.labels"
} else {
  "fine_cell_type"
}

if ("Sample_name" %in% colnames(meta_all)) {
  donor_col <- "Sample_name"
} else if ("Patient" %in% colnames(meta_all)) {
  donor_col <- "Patient"
} else {
  meta_all$Donor_Derived <- sub("^[BT]_", "", sub("_[ACGT]+-\\d+$", "", rownames(meta_all)))
  pji_seurat$Donor_Derived <- meta_all$Donor_Derived
  donor_col <- "Donor_Derived"
}

pji_seurat$Clean_Lineage <- as.character(pji_seurat@meta.data[[lineage_col]])
pji_seurat$Donor         <- as.character(pji_seurat@meta.data[[donor_col]])

# 3. Explicit Lineage Definition with Monocytes First (A = Monocytes, B = Neutrophils)
target_lineages <- list(
  "Monocytes"   = "mono",
  "Neutrophils" = "neutro",
  "NK Cells"    = "nk",
  "T Cells"     = "^t[_ ]|t[ _]cell"
)

volcano_colors <- c(
  "Upregulated in Tissue" = "#800026",
  "Enriched in Blood"     = "#1F78B4",
  "NS"                    = "grey75"
)

plot_list <- list()

# -----------------------------------------------------------------------------
# 4. ITERATIVE PSEUDOBULK DESeq2 & VOLCANO GENERATION (TOP 20 UP / DOWN)
# -----------------------------------------------------------------------------
for (ct_name in names(target_lineages)) {
  pattern <- target_lineages[[ct_name]]
  
  cat("\n=======================================================\n")
  cat("PROCESSING LINEAGE:", ct_name, "\n")
  cat("=======================================================\n")
  
  # A. Identify and subset cells
  cell_idx <- rownames(pji_seurat@meta.data)[
    grepl(pattern, pji_seurat$Clean_Lineage, ignore.case = TRUE) &
      !is.na(pji_seurat$Clean_Lineage)
  ]
  
  if (length(cell_idx) == 0) {
    warning(sprintf("No cells found matching pattern '%s' for %s. Skipping.", pattern, ct_name))
    next
  }
  
  sub_obj <- subset(pji_seurat, cells = cell_idx)
  
  # B. Filter for matched donors present in BOTH Blood and Tissue
  matched_donors <- sub_obj@meta.data %>%
    group_by(Donor) %>%
    summarise(n_compartments = n_distinct(Compartment), .groups = "drop") %>%
    filter(n_compartments == 2) %>%
    pull(Donor)
  
  cat(sprintf("[%s] Matched donors: %s\n", ct_name, paste(matched_donors, collapse = ", ")))
  
  if (length(matched_donors) < 2) {
    warning(sprintf("[%s] Fewer than 2 matched donors found. Skipping paired analysis.", ct_name))
    next
  }
  
  sub_matched <- subset(sub_obj, subset = Donor %in% matched_donors)
  sub_matched$Sample_Run <- paste(sub_matched$Donor, sub_matched$Compartment, sep = "_")
  
  cat(sprintf("[%s] Cell breakdown per library:\n", ct_name))
  print(table(Donor = sub_matched$Donor, Compartment = sub_matched$Compartment))
  
  # C. Matrix Aggregation
  raw_counts <- GetAssayData(sub_matched, assay = "RNA", layer = "counts")
  sample_factor <- factor(sub_matched$Sample_Run)
  design_mat <- model.matrix(~ 0 + sample_factor)
  colnames(design_mat) <- levels(sample_factor)
  
  pb_counts <- as.matrix(raw_counts %*% design_mat)
  
  # Filter low-count transcripts
  keep_genes  <- rowSums(pb_counts >= 10) >= 2
  pb_filtered <- pb_counts[keep_genes, ]
  cat(sprintf("[%s] Genes passing expression filter: %d\n", ct_name, nrow(pb_filtered)))
  
  # D. Build ColData
  sample_meta <- sub_matched@meta.data %>%
    dplyr::select(Sample_Run, Donor, Compartment) %>%
    distinct() %>%
    as.data.frame()
  
  rownames(sample_meta) <- NULL
  sample_meta <- sample_meta %>% column_to_rownames("Sample_Run")
  
  sample_meta <- sample_meta[colnames(pb_filtered), , drop = FALSE]
  sample_meta$Donor <- factor(sample_meta$Donor)
  sample_meta$Compartment <- factor(sample_meta$Compartment, levels = c("Blood", "Tissue"))
  
  # E. Execute Paired DESeq2 Design (~ Donor + Compartment)
  dds <- DESeqDataSetFromMatrix(
    countData = round(pb_filtered),
    colData   = sample_meta,
    design    = ~ Donor + Compartment
  )
  
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, contrast = c("Compartment", "Tissue", "Blood"))
  
  res_df <- as.data.frame(res) %>%
    rownames_to_column("Gene") %>%
    arrange(padj)
  
  csv_out <- sprintf("DESeq2_%s_Matched_Donors_Tissue_vs_Blood.csv", gsub(" ", "_", ct_name))
  write.csv(res_df, csv_out, row.names = FALSE)
  cat(sprintf("[%s] Full differential results saved to '%s'\n", ct_name, csv_out))
  
  # F. Prepare Data for Volcano Plotting (HGNC Capitalization & Bold-Italics)
  res_plot <- res_df %>%
    filter(!is.na(padj)) %>%
    mutate(
      Gene = ifelse(grepl("^LINC|^MIR", Gene, ignore.case = TRUE), Gene, toupper(Gene)),
      neg_log10_padj = -log10(padj),
      Significance = case_when(
        padj < 0.05 & log2FoldChange >= 1.0  ~ "Upregulated in Tissue",
        padj < 0.05 & log2FoldChange <= -1.0 ~ "Enriched in Blood",
        TRUE ~ "NS"
      )
    )
  
  top_up <- res_plot %>%
    filter(Significance == "Upregulated in Tissue") %>%
    slice_max(order_by = log2FoldChange, n = 20)
  
  top_down <- res_plot %>%
    filter(Significance == "Enriched in Blood") %>%
    slice_min(order_by = log2FoldChange, n = 20)
  
  # Format plotmath string for bold-italics: bolditalic('GENE')
  genes_to_label <- bind_rows(top_up, top_down) %>%
    mutate(Gene_Styled = paste0("bolditalic('", Gene, "')"))
  
  # G. Render Publication Volcano Panel with Boosted Typography
  p_volcano <- ggplot(res_plot, aes(x = log2FoldChange, y = neg_log10_padj)) +
    geom_point(aes(color = Significance), alpha = 0.65, size = 1.8) +
    scale_color_manual(values = volcano_colors) +
    geom_vline(xintercept = c(-1.0, 1.0), linetype = "dashed", color = "grey40", linewidth = 0.5) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40", linewidth = 0.5) +
    # Boosted bold-italic gene labels with white halo outline
    geom_text_repel(
      data              = genes_to_label,
      aes(label = Gene_Styled),
      parse             = TRUE,
      size              = 3.3,           # Boosted text size
      color             = "#111111",
      bg.color          = "white",
      bg.r              = 0.16,
      max.overlaps      = 80,
      box.padding       = 0.38,
      point.padding     = 0.20,
      segment.color     = "grey30",
      segment.linewidth = 0.40
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title        = element_text(face = "bold", hjust = 0.5, size = 16, margin = margin(t = 2, b = 8)),
      axis.title.x      = element_text(face = "bold", size = 13, margin = margin(t = 8)),
      axis.title.y      = element_text(face = "bold", size = 13, margin = margin(r = 8)),
      axis.text.x       = element_text(face = "bold", color = "#111111", size = 11.5),
      axis.text.y       = element_text(face = "bold", color = "#111111", size = 11.5),
      axis.line         = element_line(linewidth = 0.65, color = "#222222"),
      panel.border      = element_rect(color = "#222222", fill = NA, linewidth = 0.85),
      legend.position   = "none",
      plot.margin       = margin(t = 8, r = 12, b = 10, l = 10)
    ) +
    labs(
      title = ct_name,
      x     = expression(bold(Log[2]~Fold~Change~(Tissue~vs.~Blood))),
      y     = expression(bold(-Log[10]~Adjusted~italic(P)-value))
    )
  
  plot_list[[ct_name]] <- p_volcano
}

# -----------------------------------------------------------------------------
# 5. ASSEMBLE 2x2 PUBLICATION GRID: MONOCYTES (A), PMNs (B), NK (C), T (D)
# -----------------------------------------------------------------------------
legend_dummy <- ggplot(
  data.frame(Significance = factor(names(volcano_colors), levels = names(volcano_colors))), 
  aes(x = 1, y = 1, color = Significance)
) +
  geom_point(size = 4.0) +
  scale_color_manual(values = volcano_colors) +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.title    = element_blank(),
    legend.text     = element_text(face = "bold", size = 12.5),
    legend.margin   = margin(t = 6, b = 6)
  )

shared_legend <- cowplot::get_legend(legend_dummy)

# 2x2 Grid assembly ensuring Monocytes are A and Neutrophils are B
volcano_grid_panels <- (plot_list[["Monocytes"]] | plot_list[["Neutrophils"]]) / 
  (plot_list[["NK Cells"]]   | plot_list[["T Cells"]]) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(size = 18, face = "bold"))

final_volcano_composite <- cowplot::plot_grid(
  volcano_grid_panels,
  shared_legend,
  ncol = 1,
  rel_heights = c(1, 0.045)
)

print(final_volcano_composite)

# High-resolution exports with expanded dimensions for the larger typography
ggsave(
  "Figure_Pseudobulk_DESeq2_2x2_Grid_Top20_MonocytesFirst.png",
  plot   = final_volcano_composite,
  width  = 15.0,
  height = 13.5,
  dpi    = 300,
  bg     = "white"
)

ggsave(
  "Figure_Pseudobulk_DESeq2_2x2_Grid_Top20_MonocytesFirst.svg",
  plot   = final_volcano_composite,
  width  = 15.0,
  height = 13.5,
  device = "svg",
  bg     = "white"
)

cat("\n=======================================================\n")
cat("SUCCESS: Swapped 2x2 Grid exported to:\n")
cat(" - Figure_Pseudobulk_DESeq2_2x2_Grid_Top20_MonocytesFirst.png\n")
cat(" - Figure_Pseudobulk_DESeq2_2x2_Grid_Top20_MonocytesFirst.svg\n")
cat("=======================================================\n")


# =============================================================================
# MULTI-LINEAGE PATHWAY ENRICHMENT PIPELINE (UPREGULATED IN PJI TISSUE)
# Lineage Order: Monocytes (A), Neutrophils (B), NK Cells (C), T Cells (D)
# Database: Gene Ontology Biological Process (GO-BP) with clusterProfiler::simplify
# Export: Publication-ready 2x2 Barplot Grid with bold typography
# =============================================================================
library(clusterProfiler)
library(org.Hs.eg.db)
library(dplyr)
library(ggplot2)
library(patchwork)
library(stringr)

# 1. Aesthetics and Layout Specification
comp_cols <- c("Blood" = "#2166AC", "Tissue" = "#B2182B")

target_lineages <- c(
  "Monocytes"   = "Monocytes",
  "Neutrophils" = "Neutrophils",
  "NK Cells"    = "NK_Cells",
  "T Cells"     = "T_Cells"
)

pathway_plots <- list()
pathway_tables <- list()

# -----------------------------------------------------------------------------
# 2. ITERATIVE GO-BP OVER-REPRESENTATION ANALYSIS PER CELL TYPE
# -----------------------------------------------------------------------------
for (ct_label in names(target_lineages)) {
  file_suffix <- target_lineages[[ct_label]]
  csv_file <- sprintf("DESeq2_%s_Matched_Donors_Tissue_vs_Blood.csv", file_suffix)
  
  cat("\n=======================================================\n")
  cat("ENRICHMENT ANALYSIS:", ct_label, "\n")
  cat("=======================================================\n")
  
  if (!file.exists(csv_file)) {
    warning(sprintf("File '%s' not found. Please ensure differential CSVs exist. Skipping.", csv_file))
    next
  }
  
  de_df <- read.csv(csv_file, stringsAsFactors = FALSE)
  
  # Select significantly upregulated tissue transcripts
  up_genes <- de_df %>%
    filter(!is.na(padj) & padj < 0.05 & log2FoldChange >= 1.0) %>%
    pull(Gene) %>%
    unique()
  
  cat(sprintf("[%s] Number of significantly upregulated genes in tissue: %d\n", ct_label, length(up_genes)))
  
  if (length(up_genes) < 5) {
    warning(sprintf("[%s] Too few upregulated genes (< 5) for enrichment analysis. Skipping.", ct_label))
    next
  }
  
  # Run GO Biological Process enrichment
  ego <- enrichGO(
    gene          = up_genes,
    OrgDb         = org.Hs.eg.db,
    keyType       = "SYMBOL",
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.10
  )
  
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0) {
    cat(sprintf("[%s] Notice: No significant GO terms at padj < 0.05.\n", ct_label))
    next
  }
  
  # Explicitly call clusterProfiler::simplify to prevent generic mask errors
  ego_simp <- tryCatch({
    clusterProfiler::simplify(
      ego, 
      cutoff     = 0.7, 
      by         = "p.adjust", 
      select_fun = min
    )
  }, error = function(e) {
    cat(sprintf("[%s] Simplify failed or skipped; using unsimplified terms.\n", ct_label))
    return(ego)
  })
  
  ego_df <- as.data.frame(ego_simp)
  
  if (nrow(ego_df) == 0) {
    ego_df <- as.data.frame(ego)
  }
  
  # Save full enrichment results to disk
  csv_out <- sprintf("GO_Enrichment_Upregulated_Tissue_%s.csv", file_suffix)
  write.csv(ego_df, csv_out, row.names = FALSE)
  
  # Extract top 10 most significant pathways
  top_pathways <- head(ego_df[order(ego_df$p.adjust), ], 10)
  top_pathways$neg_log_padj <- -log10(top_pathways$p.adjust)
  
  # Clean string wrapping (max 38 characters) to prevent Y-axis label clipping
  top_pathways$Clean_Description <- str_wrap(top_pathways$Description, width = 38)
  top_pathways$Clean_Description <- factor(
    top_pathways$Clean_Description, 
    levels = rev(top_pathways$Clean_Description)
  )
  
  pathway_tables[[ct_label]] <- top_pathways
  
  # ---------------------------------------------------------------------------
  # 3. RENDER INDIVIDUAL PUBLICATION BARPLOT PANEL
  # ---------------------------------------------------------------------------
  p_bar <- ggplot(top_pathways, aes(x = neg_log_padj, y = Clean_Description)) +
    geom_bar(
      stat      = "identity", 
      fill      = unname(comp_cols["Tissue"]), 
      color     = "#1A1A1A", 
      linewidth = 0.55, 
      width     = 0.72
    ) +
    # Reference significance threshold at padj = 0.05
    geom_vline(
      xintercept = -log10(0.05), 
      linetype   = "dashed", 
      color      = "#444444", 
      linewidth  = 0.6
    ) +
    theme_classic(base_size = 12) +
    theme(
      panel.grid.major.x = element_line(color = "#EBEBEB", linewidth = 0.4),
      panel.grid.major.y = element_blank(),
      panel.border       = element_rect(color = "#222222", fill = NA, linewidth = 0.85),
      axis.line          = element_blank(),
      axis.ticks         = element_line(color = "#222222", linewidth = 0.5),
      axis.text.y        = element_text(color = "#111111", face = "bold", size = 10.5, lineheight = 0.85),
      axis.text.x        = element_text(color = "#111111", face = "bold", size = 11),
      axis.title.x       = element_text(face = "bold", size = 12, margin = margin(t = 6)),
      axis.title.y       = element_blank(),
      plot.title         = element_text(face = "bold", size = 15, hjust = 0.5, margin = margin(t = 2, b = 6)),
      plot.margin        = margin(t = 8, r = 14, b = 8, l = 8)
    ) +
    labs(
      title = ct_label,
      x     = expression(bold(-log[10] ~ "(Adjusted " * italic(P) * "-value)"))
    )
  
  pathway_plots[[ct_label]] <- p_bar
}

# -----------------------------------------------------------------------------
# 4. ASSEMBLE 2x2 PUBLICATION GRID: MONOCYTES (A), PMNs (B), NK (C), T (D)
# -----------------------------------------------------------------------------
final_pathway_grid <- (pathway_plots[["Monocytes"]] | pathway_plots[["Neutrophils"]]) / 
  (pathway_plots[["NK Cells"]]   | pathway_plots[["T Cells"]]) +
  plot_annotation(tag_levels = 'A') &
  theme(plot.tag = element_text(size = 18, face = "bold"))

print(final_pathway_grid)

# Export publication graphics
ggsave(
  "Figure_Pathway_Enrichment_Upregulated_2x2_Grid.png",
  plot   = final_pathway_grid,
  width  = 16.0,
  height = 13.5,
  dpi    = 300,
  bg     = "white"
)

ggsave(
  "Figure_Pathway_Enrichment_Upregulated_2x2_Grid.svg",
  plot   = final_pathway_grid,
  width  = 16.0,
  height = 13.5,
  device = "svg",
  bg     = "white"
)

cat("\n=======================================================\n")
cat("SUCCESS: 2x2 Pathway Enrichment Grid exported to:\n")
cat(" - Figure_Pathway_Enrichment_Upregulated_2x2_Grid.png\n")
cat(" - Figure_Pathway_Enrichment_Upregulated_2x2_Grid.svg\n")
cat("=======================================================\n")
# ===== End of file: CellSpecificPseudobulk.R =====

# ===== Start of file: Figure 1- Pseudobulk.R =====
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
# ===== End of file: Figure 1- Pseudobulk.R =====

# ===== Start of file: Figure 1 Script.R =====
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
# ===== End of file: Figure 1 Script.R =====

# ===== Start of file: Figure 2 Script (Updated).R =====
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


# ===== End of file: Figure 2 Script (Updated).R =====

# ===== Start of file: Figure 2 Script.R =====
library(Seurat)
library(harmony)
library(ggplot2)
library(patchwork)

# 1. Standard preprocessing up to PCA
pji_seurat <- FindVariableFeatures(pji_seurat, selection.method = "vst", nfeatures = 2000)
pji_seurat <- ScaleData(pji_seurat)
pji_seurat <- RunPCA(pji_seurat, verbose = FALSE)

# 2. Run Harmony integration to correct for inter-patient/batch variance
pji_seurat <- RunHarmony(pji_seurat, group.by.vars = "Sample_name", plot_convergence = FALSE)

# 3. Downstream clustering and UMAP using the integrated harmony reduction
pji_seurat <- FindNeighbors(pji_seurat, reduction = "harmony", dims = 1:30)
pji_seurat <- FindClusters(pji_seurat, resolution = 0.5)
pji_seurat <- RunUMAP(pji_seurat, reduction = "harmony", dims = 1:30)

Idents(pji_seurat) <- "labels"

# 4. Panel A: UMAP colored by Cell Type Identities
umap_celltypes <- DimPlot(pji_seurat, reduction = "umap", group.by = "labels", pt.size = 0.4, label = TRUE, repel = TRUE) +
  theme_classic(base_size = 14) +
  labs(title = "Cellular Landscape", x = "UMAP 1", y = "UMAP 2") +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16, margin = margin(b = 15)),
    legend.position = "right",
    axis.text = element_text(color = "black", size = 12),
    axis.title = element_text(face = "bold"),
    axis.line = element_line(linewidth = 0.8, color = "black"),
    axis.ticks = element_line(linewidth = 0.8, color = "black")
  )

# 5. Panel B: UMAP colored by Compartment (Blood=Blue, Tissue=Red)
umap_compartment <- DimPlot(pji_seurat, reduction = "umap", group.by = "Compartment", pt.size = 0.4) +
  scale_color_manual(values = c("Blood" = "blue", "Tissue" = "#cc0000")) +
  theme_classic(base_size = 14) +
  labs(title = "Compartment", x = "UMAP 1", y = "UMAP 2") +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16, margin = margin(b = 15)),
    legend.position = "right",
    axis.text = element_text(color = "black", size = 12),
    axis.title = element_text(face = "bold"),
    axis.line = element_line(linewidth = 0.8, color = "black"),
    axis.ticks = element_line(linewidth = 0.8, color = "black")
  )

# 6. Panel C: UMAP colored by Patient Origin (Showing smooth overlay post-Harmony)
umap_patient <- DimPlot(pji_seurat, reduction = "umap", group.by = "Sample_name", pt.size = 0.4) +
  theme_classic(base_size = 14) +
  labs(title = "Patient Origin", x = "UMAP 1", y = "UMAP 2") +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 16, margin = margin(b = 15)),
    legend.position = "right",
    axis.text = element_text(color = "black", size = 12),
    axis.title = element_text(face = "bold"),
    axis.line = element_line(linewidth = 0.8, color = "black"),
    axis.ticks = element_line(linewidth = 0.8, color = "black")
  )

# 7. Combine into the final 3-panel layout
umap_composite_3panel <- (umap_celltypes | umap_compartment | umap_patient) +
  plot_annotation(tag_levels = 'A') & 
  theme(plot.tag = element_text(size = 20, face = "bold"))

print(umap_composite_3panel)

# 8. Export integrated figure formats
ggsave("Figure_2_UMAP_Integrated.png", plot = umap_composite_3panel, width = 20, height = 6, dpi = 300, bg = "white")
ggsave("Figure_2_UMAP_Integrated.svg", plot = umap_composite_3panel, width = 20, height = 6, device = "svg", bg = "white

# -----------------------------------------------------------------------------
# INDIVIDUAL EXPORT BLOCK FOR FIGURE 2 PANELS (A, B, C)
# -----------------------------------------------------------------------------

# Panel A: Cellular Landscape UMAP
ggsave("Figure_2A_Cellular_Landscape.png", plot = umap_celltypes, width = 7, height = 5, dpi = 300, bg = "white")
ggsave("Figure_2A_Cellular_Landscape.svg", plot = umap_celltypes, width = 7, height = 5, device = "svg", bg = "white")
ggsave("Figure_2A_Cellular_Landscape.pdf", plot = umap_celltypes, width = 7, height = 5, device = "pdf", bg = "white")

# Panel B: Compartmental Origin UMAP
ggsave("Figure_2B_Compartment.png", plot = umap_compartment, width = 7, height = 5, dpi = 300, bg = "white")
ggsave("Figure_2B_Compartment.svg", plot = umap_compartment, width = 7, height = 5, device = "svg", bg = "white")
ggsave("Figure_2B_Compartment.pdf", plot = umap_compartment, width = 7, height = 5, device = "pdf", bg = "white")

# Panel C: Patient Origin UMAP
ggsave("Figure_2C_Patient_Origin.png", plot = umap_patient, width = 7, height = 5, dpi = 300, bg = "white")
ggsave("Figure_2C_Patient_Origin.svg", plot = umap_patient, width = 7, height = 5, device = "svg", bg = "white")
ggsave("Figure_2C_Patient_Origin.pdf", plot = umap_patient, width = 7, height = 5, device = "pdf", bg = "white")

#Cell Types

library(tidyverse)

# 1. Calculate cell type proportions per compartment
prop_df <- pji_seurat@meta.data %>%
  group_by(Compartment, labels) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(Compartment) %>%
  mutate(percentage = count / sum(count) * 100)

# 2. Generate publication-ready bar chart
cell_prop_plot <- ggplot(prop_df, aes(x = labels, y = percentage, fill = Compartment)) +
  geom_bar(stat = "identity", position = "dodge", color = "black", linewidth = 0.5) +
  scale_fill_manual(values = c("Blood" = "blue", "Tissue" = "#cc0000")) +
       theme_classic(base_size = 14) +
         labs(title = "Cellular Composition by Compartment", 
              x = "Cell Type", 
              y = "Percentage of Total Cells (%)") +
         theme(
           plot.title = element_text(face = "bold", hjust = 0.5, size = 16, margin = margin(b = 15)),
           axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 12),
           axis.text.y = element_text(color = "black", size = 12),
           axis.title = element_text(face = "bold"),
           legend.position = "right",
           axis.line = element_line(linewidth = 0.8, color = "black"),
           axis.ticks = element_line(linewidth = 0.8, color = "black")
         )
       
       print(cell_prop_plot)
       # -----------------------------------------------------------------------------
       # EXPORT BLOCK FOR CELLULAR COMPOSITION BAR PLOT
       # -----------------------------------------------------------------------------
       
       # 1. 300 DPI High-Resolution PNG
       ggsave("Figure_2D_Cell_Composition_BarPlot.png", 
              plot = cell_prop_plot, 
              width = 7, height = 5, 
              dpi = 300, bg = "white")
       
       # 2. SVG Vector Export (Recommended for vector editors like Illustrator/Inkscape)
       ggsave("Figure_2D_Cell_Composition_BarPlot.svg", 
              plot = cell_prop_plot, 
              width = 7, height = 5, 
              device = "svg", bg = "white")
       
       # 3. PDF Vector Export
       ggsave("Figure_2D_Cell_Composition_BarPlot.pdf", 
              plot = cell_prop_plot, 
              width = 7, height = 5, 
              device = "pdf", bg = "white")
       
       
       # -----------------------------------------------------------------------------
       # CONTINGENCY TABLE EXPORT FOR CELL COUNTS
       # -----------------------------------------------------------------------------
       
       library(tidyverse)
       
       # 1. Generate the cross-tabulation table of cell counts
       cell_count_table <- pji_seurat@meta.data %>%
         group_by(labels, Sample_name, Compartment) %>%
         summarise(Cell_Count = n(), .groups = "drop") %>%
         pivot_wider(names_from = Sample_name, values_from = Cell_Count, values_fill = 0) %>%
         arrange(Compartment, labels)
       
       # 2. Print the table to the console
       print(cell_count_table)
       
       # 3. Export the table as a publication-ready CSV file
       write.csv(cell_count_table, "Figure_2_Cell_Counts_by_Patient_and_Compartment.csv", row.names = FALSE)
# ===== End of file: Figure 2 Script.R =====

# ===== Start of file: Figure 3 Script (Updated).R =====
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
ggsave("Figure_2A_Cellular_Landscape.png", plot = umap_celltypes, width = 5.2, height = 4.8, dpi = 300, bg = "white")
ggsave("Figure_2A_Cellular_Landscape.svg", plot = umap_celltypes, width = 5.2, height = 4.8, device = "svg", bg = "white")

# Export Panel B
ggsave("Figure_2B_Compartment.png", plot = umap_compartment, width = 6.0, height = 4.8, dpi = 300, bg = "white")
ggsave("Figure_2B_Compartment.svg", plot = umap_compartment, width = 6.0, height = 4.8, device = "svg", bg = "white")

# Export Panel C
ggsave("Figure_2C_Patient_Origin.png", plot = umap_patient, width = 6.0, height = 4.8, dpi = 300, bg = "white")
ggsave("Figure_2C_Patient_Origin.svg", plot = umap_patient, width = 6.0, height = 4.8, device = "svg", bg = "white")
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
ggsave("Figure_2D_Cell_Composition_BarPlot.png", plot = cell_prop_plot, width = 5.0, height = 5.4, dpi = 300, bg = "white")
ggsave("Figure_2D_Cell_Composition_BarPlot.svg", plot = cell_prop_plot, width = 5.0, height = 5.4, device = "svg", bg = "white")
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
write.csv(cell_count_table, "Figure_2_Cell_Counts_by_Patient_and_Compartment.csv", row.names = FALSE)
# ===== End of file: Figure 3 Script (Updated).R =====

# ===== Start of file: Figure 4 Script (Updated).R =====
# =============================================================================
# SINGLE-CELL COMMUNICATION PIPELINE (CELLCHAT v2) - PJI BLOOD VS TISSUE
# FULLY EQUALIZED, QC-FILTERED, AND MATCHED COMPARATIVE PIPELINE
# =============================================================================
library(Seurat)
library(CellChat)
library(Matrix)
library(patchwork)
library(dplyr)
library(ggplot2)
library(igraph)
options(stringsAsFactors = FALSE)

# Fix RNG seed globally for reproducible downsampling and permutation tests
set.seed(42)

# -----------------------------------------------------------------------------
# HELPER FUNCTIONS & SETUP
# -----------------------------------------------------------------------------
label_map <- c(
  "Monocyte"    = "Monocytes",
  "Neutrophils" = "Neutrophils",
  "NK_cell"     = "NK Cells",
  "T_cells"     = "T Cells"
)

lineage_levels <- c("Monocytes", "Neutrophils", "NK Cells", "T Cells")

lineage_cols <- c(
  "Neutrophils" = "#D95F02", 
  "NK Cells"    = "#7570B3", 
  "Monocytes"   = "#1B9E77", 
  "T Cells"     = "#E7298A"
)
comp_cols <- c("Blood" = "#2166AC", "Tissue" = "#B2182B")

# Ingestion function enforcing QC: UMI floor, gene floor, mito cap, and gene pruning
load_sample_qc <- function(h5_path, csv_path, sample_name, 
                           min_genes = 200, 
                           min_umis  = 500, 
                           max_mito  = 20) {
  
  counts <- Read10X_h5(h5_path)
  if (is.list(counts)) {
    counts <- if ("Gene Expression" %in% names(counts)) counts[["Gene Expression"]] else counts[[1]]
  }
  
  meta <- read.csv(csv_path, row.names = 1, check.names = FALSE)
  
  # 1. Barcode intersection
  common_cells <- intersect(colnames(counts), rownames(meta))
  counts <- counts[, common_cells]
  meta   <- meta[common_cells, , drop = FALSE]
  
  # 2. Lineage mapping & pruning to explicit 4 targets
  meta$raw_label <- as.character(meta$pruned.labels)
  valid_cells    <- rownames(meta)[meta$raw_label %in% names(label_map)]
  counts         <- counts[, valid_cells]
  meta           <- meta[valid_cells, , drop = FALSE]
  
  # 3. Cell-level QC metrics
  nFeature <- Matrix::colSums(counts > 0)
  nCount   <- Matrix::colSums(counts)
  
  mito_genes <- grep("^MT-", rownames(counts), value = TRUE, ignore.case = TRUE)
  percent_mito <- if (length(mito_genes) > 0) {
    (Matrix::colSums(counts[mito_genes, , drop = FALSE]) / nCount) * 100
  } else {
    rep(0, ncol(counts))
  }
  
  # 4. Filter damaged/empty cells
  pass_qc <- which(nFeature >= min_genes & nCount >= min_umis & percent_mito <= max_mito)
  
  dropped_cells <- ncol(counts) - length(pass_qc)
  cat(sprintf("[%s] Ingested: %d | Dropped by QC: %d | Retained: %d\n", 
              sample_name, ncol(counts), dropped_cells, length(pass_qc)))
  
  counts <- counts[, pass_qc]
  meta   <- meta[pass_qc, , drop = FALSE]
  
  # 5. Gene-level pruning (drop unexpressed genes)
  genes_pass <- Matrix::rowSums(counts > 0) >= 3
  counts     <- counts[genes_pass, ]
  
  meta$labels <- factor(label_map[meta$raw_label], levels = lineage_levels)
  meta$raw_label <- NULL
  
  meta$Sample_name <- sample_name
  colnames(counts) <- paste0(sample_name, "_", colnames(counts))
  rownames(meta)   <- paste0(sample_name, "_", rownames(meta))
  
  return(list(counts = counts, meta = meta))
}

# Helper function to log-normalize count matrices
normalize_for_cellchat <- function(counts_mat) {
  NormalizeData(counts_mat, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
}

# Base Directory
base_dir <- "I:/Zach's Lab Stuff (Migrated)/Experuments (Migrated)/X031 PJICranio scRNA-seq/Cell Annotation/"

# -----------------------------------------------------------------------------
# 1. LOAD, QC-FILTER, AND INGEST SAMPLES (PAIRED DONORS: PT 2 & PT 3)
# -----------------------------------------------------------------------------
b2 <- load_sample_qc(paste0(base_dir, "PJI 2 Blood.h5"),  paste0(base_dir, "PJI2B_main.csv"), "Pt_2")
b5 <- load_sample_qc(paste0(base_dir, "PJI 5 Blood.h5"),  paste0(base_dir, "PJI5B_main.csv"), "Pt_3")
t2 <- load_sample_qc(paste0(base_dir, "PJI 2 Tissue.h5"), paste0(base_dir, "PJI2T_main.csv"), "Pt_2")
t5 <- load_sample_qc(paste0(base_dir, "PJI 5 Tissue.h5"), paste0(base_dir, "PJI5T_main.csv"), "Pt_3")

# -----------------------------------------------------------------------------
# 1B. UMI EQUALIZATION (LEVEL SEQUENCING DEPTH PLAYING FIELD)
# -----------------------------------------------------------------------------
target_umi_cap <- 3000

b2$counts <- SampleUMI(b2$counts, max.umi = target_umi_cap, upsample = FALSE)
b5$counts <- SampleUMI(b5$counts, max.umi = target_umi_cap, upsample = FALSE)
t2$counts <- SampleUMI(t2$counts, max.umi = target_umi_cap, upsample = FALSE)
t5$counts <- SampleUMI(t5$counts, max.umi = target_umi_cap, upsample = FALSE)

cat("\n--- POST-DOWNSAMPLING MEDIAN UMIs ---\n")
cat("Pt 2 Blood :", median(colSums(b2$counts)), "\n")
cat("Pt 3 Blood :", median(colSums(b5$counts)), "\n")
cat("Pt 2 Tissue:", median(colSums(t2$counts)), "\n")
cat("Pt 3 Tissue:", median(colSums(t5$counts)), "\n\n")

# Expand parallel memory headroom
options(future.globals.maxSize = 4000 * 1024^2) 
future::plan("multisession", workers = 2) 

# Define union merging helper function
combine_counts_union <- function(mat1, mat2) {
  all_genes <- union(rownames(mat1), rownames(mat2))
  
  m1_expanded <- Matrix::Matrix(0, nrow = length(all_genes), ncol = ncol(mat1), 
                                dimnames = list(all_genes, colnames(mat1)), sparse = TRUE)
  m1_expanded[rownames(mat1), ] <- mat1
  
  m2_expanded <- Matrix::Matrix(0, nrow = length(all_genes), ncol = ncol(mat2), 
                                dimnames = list(all_genes, colnames(mat2)), sparse = TRUE)
  m2_expanded[rownames(mat2), ] <- mat2
  
  cbind(m1_expanded, m2_expanded)
}

# -----------------------------------------------------------------------------
# 2. POOLED PAIRED BLOOD ANALYSIS
# -----------------------------------------------------------------------------
counts_blood <- combine_counts_union(b2$counts, b5$counts)
meta_blood   <- rbind(b2$meta, b5$meta)
norm_blood   <- normalize_for_cellchat(counts_blood)

cellchat.blood <- createCellChat(object = norm_blood, meta = meta_blood, group.by = "labels")
cellchat.blood@DB <- subsetDB(CellChatDB.human)
cellchat.blood <- subsetData(cellchat.blood)

cellchat.blood <- identifyOverExpressedGenes(cellchat.blood, do.fast = TRUE) # SPEED FIX
cellchat.blood <- identifyOverExpressedInteractions(cellchat.blood)

cellchat.blood <- computeCommunProb(cellchat.blood, type = "triMean", raw.use = TRUE, seed.use = 42)
cellchat.blood <- filterCommunication(cellchat.blood, min.cells = 10)
cellchat.blood <- computeCommunProbPathway(cellchat.blood)
cellchat.blood <- aggregateNet(cellchat.blood)
cellchat.blood <- netAnalysis_computeCentrality(cellchat.blood, slot.name = "netP")

saveRDS(cellchat.blood, file = "PJI_Blood_CellChat_v2.rds")

# -----------------------------------------------------------------------------
# 3. POOLED PAIRED TISSUE ANALYSIS
# -----------------------------------------------------------------------------
counts_tissue <- combine_counts_union(t2$counts, t5$counts)
meta_tissue   <- rbind(t2$meta, t5$meta)
norm_tissue   <- normalize_for_cellchat(counts_tissue)

cellchat.tissue <- createCellChat(object = norm_tissue, meta = meta_tissue, group.by = "labels")
cellchat.tissue@DB <- subsetDB(CellChatDB.human)
cellchat.tissue <- subsetData(cellchat.tissue)

cellchat.tissue <- identifyOverExpressedGenes(cellchat.tissue, do.fast = TRUE) # SPEED FIX
cellchat.tissue <- identifyOverExpressedInteractions(cellchat.tissue)

cellchat.tissue <- computeCommunProb(cellchat.tissue, type = "triMean", raw.use = TRUE, seed.use = 42)
cellchat.tissue <- filterCommunication(cellchat.tissue, min.cells = 10)
cellchat.tissue <- computeCommunProbPathway(cellchat.tissue)
cellchat.tissue <- aggregateNet(cellchat.tissue)
cellchat.tissue <- netAnalysis_computeCentrality(cellchat.tissue, slot.name = "netP")

saveRDS(cellchat.tissue, file = "PJI_Tissue_CellChat_v2.rds")

# -----------------------------------------------------------------------------
# 4. MERGED MASTER OBJECT (BLOOD VS TISSUE)
# -----------------------------------------------------------------------------
cellchat.blood@idents  <- factor(cellchat.blood@idents, levels = lineage_levels)
cellchat.tissue@idents <- factor(cellchat.tissue@idents, levels = lineage_levels)

object.list <- list(Blood = cellchat.blood, Tissue = cellchat.tissue)
cellchat.merged <- mergeCellChat(object.list, add.names = names(object.list), cell.prefix = TRUE)

saveRDS(cellchat.merged, file = "PJI_Merged_CellChat_v2.rds")

# -----------------------------------------------------------------------------
# 5. REVIEWER 2 SENSITIVITY ANALYSIS
# -----------------------------------------------------------------------------
# Pt 2 Tissue
norm_t2 <- normalize_for_cellchat(t2$counts)
cellchat.pt2 <- createCellChat(object = norm_t2, meta = t2$meta, group.by = "labels")
cellchat.pt2@DB <- subsetDB(CellChatDB.human)
cellchat.pt2 <- subsetData(cellchat.pt2) 
cellchat.pt2@idents <- factor(cellchat.pt2@idents, levels = lineage_levels)
cellchat.pt2 <- identifyOverExpressedGenes(cellchat.pt2, do.fast = TRUE) # SPEED FIX
cellchat.pt2 <- identifyOverExpressedInteractions(cellchat.pt2)
cellchat.pt2 <- computeCommunProb(cellchat.pt2, type = "triMean", raw.use = TRUE, seed.use = 42)
cellchat.pt2 <- filterCommunication(cellchat.pt2, min.cells = 10)
cellchat.pt2 <- computeCommunProbPathway(cellchat.pt2)
cellchat.pt2 <- aggregateNet(cellchat.pt2)
cellchat.pt2 <- netAnalysis_computeCentrality(cellchat.pt2, slot.name = "netP")
saveRDS(cellchat.pt2, file = "PJI_Pt2_Tissue.rds")

# Pt 3 Tissue (Standard Filtering: min.cells = 10)
norm_t5 <- normalize_for_cellchat(t5$counts)
cellchat.pt5 <- createCellChat(object = norm_t5, meta = t5$meta, group.by = "labels")
cellchat.pt5@DB <- subsetDB(CellChatDB.human)
cellchat.pt5 <- subsetData(cellchat.pt5) 
cellchat.pt5@idents <- factor(cellchat.pt5@idents, levels = lineage_levels)
cellchat.pt5 <- identifyOverExpressedGenes(cellchat.pt5, do.fast = TRUE) # SPEED FIX
cellchat.pt5 <- identifyOverExpressedInteractions(cellchat.pt5)
cellchat.pt5 <- computeCommunProb(cellchat.pt5, type = "triMean", raw.use = TRUE, seed.use = 42)
cellchat.pt5 <- filterCommunication(cellchat.pt5, min.cells = 10)
cellchat.pt5 <- computeCommunProbPathway(cellchat.pt5)
cellchat.pt5 <- aggregateNet(cellchat.pt5)
cellchat.pt5 <- netAnalysis_computeCentrality(cellchat.pt5, slot.name = "netP")
saveRDS(cellchat.pt5, file = "PJI_Pt3_Tissue.rds")

# Pt 3 Tissue (UNFILTERED: min.cells = 0)
cellchat.pt5_unfiltered <- createCellChat(object = norm_t5, meta = t5$meta, group.by = "labels")
cellchat.pt5_unfiltered@DB <- subsetDB(CellChatDB.human)
cellchat.pt5_unfiltered <- subsetData(cellchat.pt5_unfiltered) 
cellchat.pt5_unfiltered@idents <- factor(cellchat.pt5_unfiltered@idents, levels = lineage_levels)
cellchat.pt5_unfiltered <- identifyOverExpressedGenes(cellchat.pt5_unfiltered, do.fast = TRUE) # SPEED FIX
cellchat.pt5_unfiltered <- identifyOverExpressedInteractions(cellchat.pt5_unfiltered)
cellchat.pt5_unfiltered <- computeCommunProb(cellchat.pt5_unfiltered, type = "triMean", raw.use = TRUE, seed.use = 42)
cellchat.pt5_unfiltered <- filterCommunication(cellchat.pt5_unfiltered, min.cells = 0)
cellchat.pt5_unfiltered <- computeCommunProbPathway(cellchat.pt5_unfiltered)

# Close parallel workers to release RAM before plotting
future::plan("sequential")

# Evaluate and Categorize Conserved Pathways
pt2_pathways            <- cellchat.pt2@netP$pathways
pt5_pathways            <- cellchat.pt5@netP$pathways
pt5_unfiltered_pathways <- cellchat.pt5_unfiltered@netP$pathways

conserved_standard   <- intersect(pt2_pathways, pt5_pathways)
conserved_unfiltered <- intersect(pt2_pathways, pt5_unfiltered_pathways)
rescued_pathways     <- setdiff(conserved_unfiltered, conserved_standard)

missing_in_pt3          <- setdiff(pt2_pathways, conserved_unfiltered)
pseudoreplication_flags <- intersect(missing_in_pt3, c("SPP1", "FN1"))

cat("\n======================================================\n")
cat("DONOR-LEVEL SENSITIVITY ANALYSIS RESULTS (REVIEWER 2)\n")
cat("======================================================\n\n")
cat("1. ROBUSTLY CONSERVED PATHWAYS (MIN CELLS = 10):\n")
print(conserved_standard)
cat("\n2. RESCUED PATHWAYS (UNFILTERED):\n")
print(rescued_pathways)
cat("\n3. PSEUDOREPLICATION WARNING (DRIVEN BY PT 2 ONLY):\n")
print(pseudoreplication_flags)
cat("\n======================================================\n")

# -----------------------------------------------------------------------------
# 6. CELLCHAT FIGURES & VISUALIZATIONS
# -----------------------------------------------------------------------------

#--------
# Panel A
#--------
library(ggplot2)
library(cowplot)

# 1. Generate base barplots from CellChat
p_num <- compareInteractions(
  cellchat.merged, 
  show.legend = FALSE, 
  group = c(1, 2), 
  measure = "count"
)

p_wt <- compareInteractions(
  cellchat.merged, 
  show.legend = FALSE, 
  group = c(1, 2), 
  measure = "weight"
)

# 2. Shared publication theme with legends completely disabled
bar_theme <- theme_classic(base_size = 11) +
  theme(
    axis.line = element_line(color = "#222222", linewidth = 0.6),
    axis.ticks = element_line(color = "#222222", linewidth = 0.5),
    axis.text.x = element_text(color = "#222222", face = "bold", size = 12),
    axis.text.y = element_text(color = "#222222", face = "bold", size = 12),
    axis.title.x = element_blank(),
    axis.title.y = element_text(color = "#222222", face = "bold", size = 11, margin = margin(r = 6)),
    plot.title = element_blank(),
    legend.position = "none",
    panel.grid.major.y = element_line(color = "#EBEBEB", linewidth = 0.4),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(t = 12, r = 10, b = 6, l = 8)
  )

# 3. Explicitly remap aes(fill = dataset) to enforce comp_cols without legend
recolor_cellchat_bar <- function(p, y_label) {
  p$layers[[1]]$mapping <- aes(fill = dataset)
  
  p_styled <- p + 
    scale_fill_manual(values = comp_cols, guide = "none") +
    bar_theme +
    labs(y = y_label)
  
  text_layer_idx <- which(sapply(p_styled$layers, function(l) inherits(l$geom, "GeomText")))
  if (length(text_layer_idx) > 0) {
    p_styled$layers[[text_layer_idx]]$aes_params$fontface <- "bold"
    p_styled$layers[[text_layer_idx]]$aes_params$colour <- "#222222"
    p_styled$layers[[text_layer_idx]]$aes_params$size <- 3.8
  }
  
  return(p_styled)
}

p_num_pretty <- recolor_cellchat_bar(p_num, "Number of Inferred Interactions")
p_wt_pretty  <- recolor_cellchat_bar(p_wt, "Interaction Strength")

# 4. Assemble side-by-side
p_global_polished <- cowplot::plot_grid(
  p_num_pretty, 
  p_wt_pretty, 
  nrow = 1, 
  align = "h", 
  axis = "tb"
)

# 5. Export clean PNG
ggsave(
  "Figure_Global_Interactions_Count_Weight_Polished.png", 
  plot = p_global_polished, 
  width = 5.2, 
  height = 3.6, 
  dpi = 300, 
  bg = "white"
)

#------
#Panel B
#------
library(ComplexHeatmap)
library(circlize)

# 1. Compute exact differential weight matrix
diff_mat <- cellchat.merged@net$Tissue$weight - cellchat.merged@net$Blood$weight

# Restore full standard lineage names and ordering
cell_order <- c("Neutrophils", "Monocytes", "NK Cells", "T Cells")
diff_mat <- diff_mat[cell_order, cell_order]

# 2. Define symmetrical diverging palette centered at 0
max_abs <- max(abs(diff_mat), na.rm = TRUE)
col_fun <- colorRamp2(
  c(-max_abs, 0, max_abs), 
  c("#2166AC", "#F7F7F7", "#B2182B")
)

# 3. Render heatmap without colored annotation bars, with smaller horizontal text
ht_diff <- Heatmap(
  diff_mat,
  name = "Interaction\nStrength:\nTissue \nvs. Blood",
  col = col_fun,
  rect_gp = gpar(col = "white", lwd = 2.5),
  width = unit(7.0, "cm"),
  height = unit(7.0, "cm"),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_names_side = "left",
  column_names_side = "top",
  column_names_rot = 0,         # Horizontal top labels
  column_names_centered = TRUE,
  row_title = "Source (Sender)",
  column_title = "Target (Receiver)",
  row_title_gp = gpar(fontsize =8.5, fontface = "bold"),
  column_title_gp = gpar(fontsize = 8.5, fontface = "bold"),
  # Sized down to prevent collision across 7 cm width
  row_names_gp = gpar(fontsize = 8.5, fontface = "bold"),
  column_names_gp = gpar(fontsize = 8.5, fontface = "bold"),
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = 10, fontface = "bold"),
    labels_gp = gpar(fontsize = 8.5),
    legend_height = unit(4, "cm")
  )
)

# 4. Export clean PNG with tight margins
png("Figure_3_Differential_Heatmap_Clean_FullNames.png", width = 5.8, height = 4.8, units = "in", res = 300)
draw(ht_diff, padding = unit(c(3, 3, 3, 3), "mm"))
dev.off()

#------
#Panel B2
#------
library(ComplexHeatmap)
library(circlize)

# 1. Compute exact differential count matrix
diff_mat <- cellchat.merged@net$Tissue$count - cellchat.merged@net$Blood$count

# Restore full standard lineage names and ordering
cell_order <- c("Neutrophils", "Monocytes", "NK Cells", "T Cells")
diff_mat <- diff_mat[cell_order, cell_order]

# 2. Define symmetrical diverging palette centered at 0
max_abs <- max(abs(diff_mat), na.rm = TRUE)
col_fun <- colorRamp2(
  c(-max_abs, 0, max_abs), 
  c("#2166AC", "#F7F7F7", "#B2182B")
)

# 3. Render heatmap without colored annotation bars, with smaller horizontal text
ht_diff <- Heatmap(
  diff_mat,
  name = "Interaction\nCount:\nTissue \nvs. Blood",
  col = col_fun,
  rect_gp = gpar(col = "white", lwd = 2.5),
  width = unit(7.0, "cm"),
  height = unit(7.0, "cm"),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_names_side = "left",
  column_names_side = "top",
  column_names_rot = 0,         # Horizontal top labels
  column_names_centered = TRUE,
  row_title = "Source (Sender)",
  column_title = "Target (Receiver)",
  row_title_gp = gpar(fontsize =8.5, fontface = "bold"),
  column_title_gp = gpar(fontsize = 8.5, fontface = "bold"),
  # Sized down to prevent collision across 7 cm width
  row_names_gp = gpar(fontsize = 8.5, fontface = "bold"),
  column_names_gp = gpar(fontsize = 8.5, fontface = "bold"),
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = 10, fontface = "bold"),
    labels_gp = gpar(fontsize = 8.5),
    legend_height = unit(4, "cm")
  )
)

# 4. Export clean PNG with tight margins
png("Figure_3_DifferentialCount_Heatmap_Clean_FullNames.png", width = 5.8, height = 4.8, units = "in", res = 300)
draw(ht_diff, padding = unit(c(3, 3, 3, 3), "mm"))
dev.off()

#-------
#Panel C
#-------
p_ranknet <- rankNet(
  cellchat.merged, 
  mode = "comparison", 
  measure = "weight",
  color.use = c(comp_cols["Blood"], comp_cols["Tissue"]),
  stacked = TRUE, 
  do.stat = TRUE
)

p_ranknet_pretty <- p_ranknet + 
  theme_classic(base_size = 11) +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid.major.x = element_line(color = "#E5E5E5", linewidth = 0.4),
    axis.text.y = element_text(face = "bold", color = "#222222", size = 10),
    axis.text.x = element_text(color = "#333333"),
    axis.title = element_text(face = "bold", size = 11),
    plot.title = element_text(face = "bold", size = 13, hjust = 0, margin = margin(b = 8)),
    legend.position = "top",
    legend.justification = "right",
    legend.title = element_blank(),
    legend.text = element_text(size = 10),
    plot.margin = margin(t = 12, r = 18, b = 12, l = 10)
  ) +
  labs(
    title = "Top Signaling Pathways",
    x = "Signaling Pathway",
    y = "Relative Information Flow"
  )

ggsave("Figure_4_Top_Signaling_Pathways_RankNet.png", plot = p_ranknet_pretty, width = 6.5, height = 8.5, dpi = 300, bg = "white")


#------
#Panel D
#------

# NEW Figure 4C: Arrows rendered over points, reduced vertical height, boosted typography, concise axis titles
library(ggplot2)
library(dplyr)

# 1. Compute baseline scatter data from CellChat objects
p.blood  <- netAnalysis_signalingRole_scatter(cellchat.blood)
p.tissue <- netAnalysis_signalingRole_scatter(cellchat.tissue)

df.blood  <- p.blood$data %>% mutate(Group = "Blood")
df.tissue <- p.tissue$data %>% mutate(Group = "Tissue")
plot_data <- bind_rows(df.blood, df.tissue)

plot_arrows <- inner_join(
  df.blood %>% dplyr::select(labels, x, y), 
  df.tissue %>% dplyr::select(labels, xend = x, yend = y), 
  by = "labels"
)

# 2. Render plot arranged in a vertical column (nrow = 4, ncol = 1)
p_vector_roles_vertical <- ggplot(plot_data, aes(x = x, y = y, color = Group)) +
  # 1st layer: Condition points (drawn underneath the arrows)
  geom_point(
    aes(shape = Group, fill = Group), 
    size = 3.5, 
    stroke = 0.7, 
    color = "black"
  ) +
  # 2nd layer: Directed vector arrows (drawn on top of points)
  geom_segment(
    data = plot_arrows, 
    aes(x = x, y = y, xend = xend, yend = yend), 
    arrow = arrow(length = unit(0.20, "cm"), type = "closed"), 
    color = "#222222", 
    linewidth = 0.75, 
    inherit.aes = FALSE
  ) +
  facet_wrap(~labels, nrow = 4, ncol = 1, scales = "fixed") + 
  scale_fill_manual(values = comp_cols) +
  scale_color_manual(values = comp_cols) +
  scale_shape_manual(values = c("Blood" = 21, "Tissue" = 24)) +
  theme_classic(base_size = 11) +
  theme(
    # Reduced vertical height per panel (aspect.ratio < 1)
    aspect.ratio = 0.80,
    panel.grid.major = element_line(color = "#EBEBEB", linewidth = 0.4),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "#222222", fill = NA, linewidth = 0.8),
    panel.spacing.y = unit(2.0, "mm"),
    axis.line = element_blank(),
    # Increased typography sizing
    axis.text = element_text(color = "#222222", face = "bold", size = 10.5),
    axis.title.x = element_text(face = "bold", size = 11.5, margin = margin(t = 5)),
    axis.title.y = element_text(face = "bold", size = 11.5, margin = margin(r = 5)),
    # Compact, larger strip header labels
    strip.background = element_rect(fill = "#F7F7F7", color = "#222222", linewidth = 0.8),
    strip.text = element_text(face = "bold", size = 11.5, color = "#222222", margin = margin(t = 3, b = 3)),
    plot.title = element_text(face = "bold", size = 12.5, hjust = 0, margin = margin(b = 4)),
    # Legend formatting
    legend.position = "top",
    legend.justification = "right",
    legend.title = element_blank(),
    legend.text = element_text(face = "bold", size = 11),
    legend.key.size = unit(3.5, "mm"),
    legend.margin = margin(b = -2),
    plot.margin = margin(t = 4, r = 6, b = 4, l = 4)
  ) +
  labs(
    title = "Signaling Role Shift",
    x = "Outgoing Strength", 
    y = "Incoming Strength"
  )

# 3. Export tighter vertical footprint with reduced height
ggsave(
  "Figure_Signaling_Role_Vectors_Vertical_Optimized.png", 
  plot = p_vector_roles_vertical, 
  width = 3.3, 
  height = 8.4, 
  dpi = 300, 
  bg = "white"
)


# =============================================================================
# FIGURE 5: CELL-SPECIFIC PATHWAY DYNAMICS (2x2 GRID)
# Titles restricted to cell type only
# =============================================================================
library(ggplot2)
library(ggrepel)
library(patchwork)
library(dplyr)

# 1. Generate the base CellChat plots 
p_mono   <- netAnalysis_signalingChanges_scatter(cellchat.merged, idents.use = "Monocytes")
p_neutro <- netAnalysis_signalingChanges_scatter(cellchat.merged, idents.use = "Neutrophils")
p_nk     <- netAnalysis_signalingChanges_scatter(cellchat.merged, idents.use = "NK Cells")
p_tcell  <- netAnalysis_signalingChanges_scatter(cellchat.merged, idents.use = "T Cells")

# 2. Define the formatting extraction function
format_dynamics_scatter <- function(cc_plot, cell_type_title) {
  # Extract underlying plot data from the CellChat object
  df <- cc_plot$data
  
  # Map enrichment based on net shift using correct column names 'outgoing' and 'incoming'
  df <- df %>% 
    mutate(Enrichment = ifelse(outgoing + incoming > 0, "Tissue", "Blood"))
  
  ggplot(df, aes(x = outgoing, y = incoming, label = labels, color = Enrichment)) +
    # Zero-intercept axes for baseline reference
    geom_vline(xintercept = 0, linetype = "dashed", color = "#888888", linewidth = 0.6) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#888888", linewidth = 0.6) +
    
    # Pathway Points
    geom_point(size = 3.5, alpha = 0.85) +
    scale_color_manual(values = comp_cols) +
    
    # White-Halo Repelled Labels to fix dense overlap
    geom_text_repel(
      size = 3.6, 
      fontface = "bold",
      box.padding = 0.6,
      point.padding = 0.3,
      max.overlaps = Inf,
      segment.color = "#777777",
      segment.size = 0.35,
      bg.color = "white",
      bg.r = 0.15
    ) +
    
    # Strict Thematic Styling
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 14, margin = margin(b = 10)),
      axis.text = element_text(face = "bold", color = "#222222", size = 10),
      axis.title = element_text(face = "bold", size = 11.5),
      panel.grid.major = element_line(color = "#EBEBEB", linewidth = 0.4),
      panel.border = element_rect(color = "#222222", fill = NA, linewidth = 0.8),
      legend.position = "none",
      aspect.ratio = 1, # Forces perfect square panels
      plot.margin = margin(t = 10, r = 10, b = 10, l = 10)
    ) +
    labs(
      title = cell_type_title, # Removed the paste0() concatenation here
      x = "Differential Outgoing Strength",
      y = "Differential Incoming Strength"
    )
}

# 3. Apply formatting to the objects
p_mono_clean   <- format_dynamics_scatter(p_mono, "Monocytes")
p_neutro_clean <- format_dynamics_scatter(p_neutro, "Neutrophils")
p_nk_clean     <- format_dynamics_scatter(p_nk, "NK Cells")
p_tcell_clean  <- format_dynamics_scatter(p_tcell, "T Cells")

# 4. Assemble clean 2x2 multi-panel grid
pathway_dynamics_grid <- (p_mono_clean | p_neutro_clean) / (p_nk_clean | p_tcell_clean) +
  plot_annotation(tag_levels = 'A') & 
  theme(plot.tag = element_text(size = 18, face = "bold"))

print(pathway_dynamics_grid)

# 5. High-resolution export
ggsave("Figure_Signaling_Dynamics_Grid.png", plot = pathway_dynamics_grid, width = 11, height = 11, dpi = 300, bg = "white")

# =============================================================================
# FIGURE 6: L-R BUBBLE PLOT WITH PATHWAYS ON LEFT, LIGANDS ON RIGHT
# Features: Broken facet boxes per pathway, Left = Pathway headers, 
#           Right = Exact Ligand-Receptor pairs, unified legend.
# =============================================================================
if (!requireNamespace("ggh4x", quietly = TRUE)) install.packages("ggh4x")
library(ggplot2)
library(CellChat)
library(dplyr)
library(tidyr)
library(stringr)
library(ggh4x)

# 1. Generate base bubble object from CellChat
p_base <- netVisual_bubble(
  cellchat.merged, 
  sources.use = c("Monocytes", "Neutrophils", "NK Cells"),
  targets.use = "T Cells",
  comparison = c(1, 2),
  remove.isolate = TRUE
)

# 2. Extract underlying data and map pathway names
bubble_df <- p_base$data %>%
  mutate(
    Sender = sub(" ->.*", "", source.target),
    Compartment = factor(
      ifelse(grepl("Tissue", dataset) | grepl("Tissue", source.target), "Tissue", "Blood"),
      levels = c("Blood", "Tissue")
    )
  )

if (!"pathway_name" %in% colnames(bubble_df) || any(is.na(bubble_df$pathway_name))) {
  db_interactions <- CellChatDB.human$interaction
  bubble_df <- bubble_df %>%
    left_join(
      db_interactions %>% dplyr::select(interaction_name, pathway_name),
      by = "interaction_name"
    )
}

active_pairs <- bubble_df %>%
  group_by(interaction_name_2) %>%
  filter(any(prob > 0)) %>%
  pull(interaction_name_2) %>%
  unique()

bubble_df <- bubble_df %>%
  filter(interaction_name_2 %in% active_pairs)

# 3. Hierarchy ordering based on RankNet flow (Tissue down to Blood)
ranknet_pathway_order <- c(
  "MHC-I", "MIF", "JAM", "LCK", "ICAM", "CD99", 
  "CLEC", "GALECTIN", "APP", "ADGRE", "CypA"
)

present_pathways     <- intersect(ranknet_pathway_order, unique(bubble_df$pathway_name))
other_pathways       <- setdiff(unique(bubble_df$pathway_name), ranknet_pathway_order)
final_pathway_levels <- c(present_pathways, other_pathways)

# Factor hierarchy: top RankNet pathways render at top of y-axis
bubble_df <- bubble_df %>%
  mutate(pathway_name = factor(pathway_name, levels = final_pathway_levels)) %>%
  arrange(pathway_name, interaction_name_2) %>%
  mutate(interaction_name_2 = factor(interaction_name_2, levels = rev(unique(interaction_name_2))))

# Shared discrete breaks for unified legend
shared_breaks <- c(0.15, 0.20, 0.25, 0.30, 0.35)

# 4. Render plot: Left Pathway boxes (switch = "y") and Right-side L-R names
p_bubble_boxed_split <- ggplot(bubble_df, aes(x = Sender, y = interaction_name_2)) +
  geom_point(
    aes(size = prob, fill = prob),
    shape = 21,
    color = "#222222",
    stroke = 0.4
  ) +
  # 2D faceting: Columns = Compartments (top), Rows = Pathway blocks (switched to left)
  facet_grid2(
    pathway_name ~ Compartment, 
    scales = "free", 
    space = "free", 
    switch = "y"
  ) +
  # Force individual ligand-receptor text labels to the right-hand axis
  scale_y_discrete(position = "right") +
  
  # Unified plasma scale
  scale_fill_viridis_c(
    option = "plasma",
    direction = 1,
    name = "Commun. Prob.",
    breaks = shared_breaks,
    guide = guide_legend(
      override.aes = list(shape = 21, color = "#222222", stroke = 0.5)
    )
  ) +
  scale_size_continuous(
    range = c(2.5, 6.5),
    name = "Commun. Prob.",
    breaks = shared_breaks,
    guide = guide_legend()
  ) +
  
  theme_classic(base_size = 11) +
  theme(
    # Panel borders around every facet block
    panel.border = element_rect(color = "#222222", fill = NA, linewidth = 0.7),
    panel.grid.major = element_line(color = "#EFEFEF", linewidth = 0.35),
    panel.spacing.x = unit(4, "mm"),
    panel.spacing.y = unit(1.8, "mm"),
    axis.line = element_blank(),
    
    # Strip appearance: Left pathway boxes
    strip.background = element_rect(fill = "#F2F2F2", color = "#222222", linewidth = 0.7),
    strip.text.x = element_text(face = "bold", size = 11, color = "#222222", margin = margin(t = 4, b = 4)),
    strip.text.y.left = element_text(face = "bold", size = 9.5, color = "#222222", angle = 0, hjust = 0.5),
    strip.placement = "outside",
    
    # Axis styling: L-R names right-aligned
    axis.text.x = element_text(angle = 35, hjust = 1, color = "#222222", face = "bold", size = 10),
    axis.text.y.right = element_text(color = "#222222", face = "bold", size = 8.8, margin = margin(l = 6)),
    axis.title = element_blank(),
    
    # Header & Legend formatting
    plot.title = element_text(face = "bold", hjust = 0.5, size = 13, margin = margin(b = 10)),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 9.5),
    legend.text = element_text(size = 8.5),
    legend.key = element_blank(),
    plot.margin = margin(t = 8, r = 10, b = 8, l = 6)
  ) +
  labs(title = "Signaling to T Cells")

print(p_bubble_boxed_split)

# 5. High-resolution export
ggsave("Figure_6_Pathway_Blocks_RightLabels.png", plot = p_bubble_boxed_split, width = 8.2, height = 10.2, dpi = 300, bg = "white")
ggsave("Figure_6_Pathway_Blocks_RightLabels.svg", plot = p_bubble_boxed_split, width = 8.2, height = 10.2, device = "svg", bg = "white")


# =============================================================================
# FIXED: NEUTROPHIL-CENTRIC SIGNALING (BLOOD VS. TISSUE COMPOSITE)
# Dynamically queries only detected pathways to avoid "Cannot find ..." errors
# =============================================================================
if (!requireNamespace("ggh4x", quietly = TRUE)) install.packages("ggh4x")
if (!requireNamespace("patchwork", quietly = TRUE)) install.packages("patchwork")
library(ggplot2)
library(CellChat)
library(dplyr)
library(tidyr)
library(stringr)
library(ggh4x)
library(patchwork)

other_lineages <- c("Monocytes", "NK Cells", "T Cells")

# Candidate non-MHC functional pathways
focal_candidates <- c(
  "CXCL", "CCL", "IL1", "MIF", "ANNEXIN", 
  "ICAM", "JAM", "CD99", "CLEC", "VISFATIN", 
  "GALECTIN", "APP", "CypA", "TNF"
)

# Extract pathways actually detected in the datasets to prevent netVisual_bubble errors
if (is.list(cellchat.merged@netP)) {
  detected_pathways <- unique(unlist(lapply(cellchat.merged@netP, function(x) x$pathways)))
} else {
  detected_pathways <- cellchat.merged@netP$pathways
}

# Keep only detected pathways
focal_pathways <- intersect(focal_candidates, detected_pathways)
cat("Querying verified detected pathways:\n", paste(focal_pathways, collapse = ", "), "\n\n")

shared_breaks <- c(0.15, 0.20, 0.25, 0.30, 0.35)

# Reference lookup table from CellChatDB
db_interactions <- CellChatDB.human$interaction %>%
  dplyr::select(interaction_name, interaction_name_2, pathway_name) %>%
  distinct()

prepare_bubble_df_with_blood <- function(cellchat_obj, sources, targets, focal_paths, is_incoming = TRUE) {
  p_base <- netVisual_bubble(
    cellchat_obj,
    sources.use = sources,
    targets.use = targets,
    signaling   = focal_paths,
    comparison  = c(1, 2),
    remove.isolate = FALSE
  )
  
  df <- p_base$data
  
  if (is_incoming) {
    df <- df %>% mutate(Partner = sub(" ->.*", "", source.target))
  } else {
    df <- df %>% mutate(Partner = sub(" \\(.*", "", sub(".*-> ", "", source.target)))
  }
  
  df <- df %>%
    mutate(
      Compartment = factor(
        ifelse(grepl("Tissue", dataset) | grepl("Tissue", source.target), "Tissue", "Blood"),
        levels = c("Blood", "Tissue")
      )
    )
  
  # Safe pathway mapping
  if (!"pathway_name" %in% colnames(df)) {
    if ("interaction_name" %in% colnames(df)) {
      df <- df %>%
        left_join(
          db_interactions %>% dplyr::select(interaction_name, pathway_name) %>% distinct(),
          by = "interaction_name"
        )
    } else if ("interaction_name_2" %in% colnames(df)) {
      df <- df %>%
        left_join(
          db_interactions %>% dplyr::select(interaction_name_2, pathway_name) %>% distinct(),
          by = "interaction_name_2"
        )
    }
  }
  
  # Fallback regex for pathway attribution
  df <- df %>%
    mutate(
      pathway_name = case_when(
        !is.na(pathway_name) ~ pathway_name,
        grepl("^CXCL", interaction_name_2) ~ "CXCL",
        grepl("^CCL", interaction_name_2) ~ "CCL",
        grepl("^IL1", interaction_name_2) ~ "IL1",
        grepl("^MIF", interaction_name_2) ~ "MIF",
        grepl("^ANXA", interaction_name_2) ~ "ANNEXIN",
        grepl("^ICAM", interaction_name_2) ~ "ICAM",
        grepl("^JAM|^F11R", interaction_name_2) ~ "JAM",
        grepl("^CD99", interaction_name_2) ~ "CD99",
        grepl("^CLEC", interaction_name_2) ~ "CLEC",
        grepl("^NAMPT", interaction_name_2) ~ "VISFATIN",
        grepl("^LGALS", interaction_name_2) ~ "GALECTIN",
        grepl("^APP", interaction_name_2) ~ "APP",
        grepl("^PPIA", interaction_name_2) ~ "CypA",
        TRUE ~ "Other"
      )
    )
  
  # Retain pairs with non-zero probability in at least one condition
  active_pairs <- df %>%
    group_by(interaction_name_2) %>%
    filter(any(prob > 0)) %>%
    pull(interaction_name_2) %>%
    unique()
  
  df <- df %>%
    filter(interaction_name_2 %in% active_pairs)
  
  return(df)
}

# 1. Extract data safely
df_incoming <- prepare_bubble_df_with_blood(cellchat.merged, sources = other_lineages, targets = "Neutrophils", focal_paths = focal_pathways, is_incoming = TRUE)
df_outgoing <- prepare_bubble_df_with_blood(cellchat.merged, sources = "Neutrophils", targets = other_lineages, focal_paths = focal_pathways, is_incoming = FALSE)

# 2. Re-establish pathway rank
pathway_order <- c("CXCL", "CCL", "IL1", "MIF", "ANNEXIN", "ICAM", "JAM", "CD99", "CLEC", "VISFATIN", "GALECTIN", "APP", "CypA")

order_interactions <- function(df, p_order) {
  present_p <- intersect(p_order, unique(df$pathway_name))
  other_p   <- setdiff(unique(df$pathway_name), p_order)
  final_p   <- c(present_p, other_p)
  
  df %>%
    mutate(pathway_name = factor(pathway_name, levels = final_p)) %>%
    arrange(pathway_name, interaction_name_2) %>%
    mutate(interaction_name_2 = factor(interaction_name_2, levels = rev(unique(interaction_name_2))))
}

df_incoming <- order_interactions(df_incoming, pathway_order)
df_outgoing <- order_interactions(df_outgoing, pathway_order)

# 3. Panel A: Incoming to Neutrophils (Blood & Tissue)
p_incoming <- ggplot(df_incoming %>% filter(prob > 0), aes(x = Partner, y = interaction_name_2)) +
  geom_point(aes(size = prob, fill = prob), shape = 21, color = "#222222", stroke = 0.4) +
  facet_grid2(
    pathway_name ~ Compartment, 
    scales = "free_y", 
    space = "free_y", 
    drop = FALSE,
    switch = "y"
  ) +
  scale_y_discrete(position = "right") +
  scale_x_discrete(drop = FALSE) +
  scale_fill_viridis_c(
    option = "plasma", direction = 1, name = "Commun. Prob.",
    breaks = shared_breaks, guide = guide_legend(override.aes = list(shape = 21, color = "#222222", stroke = 0.5))
  ) +
  scale_size_continuous(range = c(2.5, 6.5), name = "Commun. Prob.", breaks = shared_breaks, guide = guide_legend()) +
  theme_classic(base_size = 11) +
  theme(
    panel.border = element_rect(color = "#222222", fill = NA, linewidth = 0.7),
    panel.grid.major = element_line(color = "#EFEFEF", linewidth = 0.35),
    panel.spacing.x = unit(3.5, "mm"),
    panel.spacing.y = unit(1.8, "mm"),
    axis.line = element_blank(),
    strip.background = element_rect(fill = "#F2F2F2", color = "#222222", linewidth = 0.7),
    strip.text.x = element_text(face = "bold", size = 10.5, color = "#222222", margin = margin(t = 4, b = 4)),
    strip.text.y.left = element_text(face = "bold", size = 9, color = "#222222", angle = 0, hjust = 0.5),
    strip.placement = "outside",
    axis.text.x = element_text(angle = 35, hjust = 1, color = "#222222", face = "bold", size = 9.5),
    axis.text.y.right = element_text(color = "#222222", face = "bold", size = 8.5, margin = margin(l = 5)),
    axis.title = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 12.5, margin = margin(b = 10)),
    legend.position = "none",
    plot.margin = margin(t = 8, r = 8, b = 8, l = 6)
  ) +
  labs(title = "Signaling to Neutrophils (Incoming)")

# 4. Panel B: Outgoing from Neutrophils (Blood & Tissue)
p_outgoing <- ggplot(df_outgoing %>% filter(prob > 0), aes(x = Partner, y = interaction_name_2)) +
  geom_point(aes(size = prob, fill = prob), shape = 21, color = "#222222", stroke = 0.4) +
  facet_grid2(
    pathway_name ~ Compartment, 
    scales = "free_y", 
    space = "free_y", 
    drop = FALSE,
    switch = "y"
  ) +
  scale_y_discrete(position = "right") +
  scale_x_discrete(drop = FALSE) +
  scale_fill_viridis_c(
    option = "plasma", direction = 1, name = "Commun. Prob.",
    breaks = shared_breaks, guide = guide_legend(override.aes = list(shape = 21, color = "#222222", stroke = 0.5))
  ) +
  scale_size_continuous(range = c(2.5, 6.5), name = "Commun. Prob.", breaks = shared_breaks, guide = guide_legend()) +
  theme_classic(base_size = 11) +
  theme(
    panel.border = element_rect(color = "#222222", fill = NA, linewidth = 0.7),
    panel.grid.major = element_line(color = "#EFEFEF", linewidth = 0.35),
    panel.spacing.x = unit(3.5, "mm"),
    panel.spacing.y = unit(1.8, "mm"),
    axis.line = element_blank(),
    strip.background = element_rect(fill = "#F2F2F2", color = "#222222", linewidth = 0.7),
    strip.text.x = element_text(face = "bold", size = 10.5, color = "#222222", margin = margin(t = 4, b = 4)),
    strip.text.y.left = element_text(face = "bold", size = 9, color = "#222222", angle = 0, hjust = 0.5),
    strip.placement = "outside",
    axis.text.x = element_text(angle = 35, hjust = 1, color = "#222222", face = "bold", size = 9.5),
    axis.text.y.right = element_text(color = "#222222", face = "bold", size = 8.5, margin = margin(l = 5)),
    axis.title = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 12.5, margin = margin(b = 10)),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 9.5),
    legend.text = element_text(size = 8.5),
    legend.key = element_blank(),
    plot.margin = margin(t = 8, r = 10, b = 8, l = 6)
  ) +
  labs(title = "Signaling from Neutrophils (Outgoing)")

# 5. Composite assembly
p_neutrophil_duo_blood <- p_incoming + p_outgoing + 
  plot_layout(widths = c(1, 1.15))

print(p_neutrophil_duo_blood)

# 6. High-resolution export
ggsave("Figure_Neutrophil_Bidirectional_Blood_Tissue.png", plot = p_neutrophil_duo_blood, width = 16.0, height = 11.0, dpi = 300, bg = "white")
ggsave("Figure_Neutrophil_Bidirectional_Blood_Tissue.svg", plot = p_neutrophil_duo_blood, width = 16.0, height = 11.0, device = "svg", bg = "white")



#OLD FIGURES
#--------------------------------------------------------------------------------
## FIGURE 3: Summary Differential Interaction Circle Plot (WEIGHT-BASED, EQUALIZED)
# -----------------------------------------------------------------------------
png("Figure_3_Differential_Circle_Plot_Counts.png", width = 8.5, height = 8.5, units = "in", res = 300)
par(mfrow = c(1, 1), mar = c(2, 2, 3, 2), xpd = TRUE)

netVisual_diffInteraction(
  cellchat.merged,
  comparison = c(1, 2), # 1 = Blood, 2 = Tissue
  measure = "count",
  color.use = lineage_cols[levels(cellchat.merged@idents$joint)],
  color.edge = c(comp_cols["Tissue"], comp_cols["Blood"]),
  title.name = "Differential Interaction Count (Tissue vs. Blood)",
  sources.use = NULL,
  targets.use = NULL,
  remove.isolate = FALSE,
  top = 1,
  weight.scale = TRUE, # Global scaling restored
  vertex.weight = 4,
  vertex.size.max = 28,
  vertex.label.cex = 1.1,
  vertex.label.color = "#1A1A1A",
  edge.width.max = 8,
  alpha.edge = 0.75,
  label.edge = FALSE,
  edge.curved = 0.25,
  shape = "circle",
  layout = in_circle(),
  margin = 0.25,
  arrow.width = 1.8,
  arrow.size = 0.8
)
dev.off()

png("Figure_3_Differential_Circle_Plot_Strength.png", width = 8.5, height = 8.5, units = "in", res = 300)
par(mfrow = c(1, 1), mar = c(2, 2, 3, 2), xpd = TRUE)

netVisual_diffInteraction(
  cellchat.merged,
  comparison = c(1, 2), # 1 = Blood, 2 = Tissue
  measure = "weight",
  color.use = lineage_cols[levels(cellchat.merged@idents$joint)],
  color.edge = c(comp_cols["Tissue"], comp_cols["Blood"]),
  title.name = "Differential Interaction Strength (Tissue vs. Blood)",
  sources.use = NULL,
  targets.use = NULL,
  remove.isolate = FALSE,
  top = 1,
  weight.scale = TRUE, # Global scaling restored
  vertex.weight = 4,
  vertex.size.max = 28,
  vertex.label.cex = 1.1,
  vertex.label.color = "#1A1A1A",
  edge.width.max = 8,
  alpha.edge = 0.75,
  label.edge = FALSE,
  edge.curved = 0.25,
  shape = "circle",
  layout = in_circle(),
  margin = 0.25,
  arrow.width = 1.8,
  arrow.size = 0.8
)
dev.off()

## Signaling Role Scatter Plots (Blood vs. Tissue Change Vectors)
# -----------------------------------------------------------------------------
p.blood <- netAnalysis_signalingRole_scatter(cellchat.blood)
p.tissue <- netAnalysis_signalingRole_scatter(cellchat.tissue)

df.blood  <- p.blood$data %>% mutate(Group = "Blood")
df.tissue <- p.tissue$data %>% mutate(Group = "Tissue")
plot_data <- bind_rows(df.blood, df.tissue)

plot_arrows <- inner_join(
  df.blood %>% dplyr::select(labels, x, y), 
  df.tissue %>% dplyr::select(labels, xend = x, yend = y), 
  by = "labels"
)

p_vector_roles <- ggplot(plot_data, aes(x = x, y = y, color = Group)) +
  geom_segment(
    data = plot_arrows, 
    aes(x = x, y = y, xend = xend, yend = yend), 
    arrow = arrow(length = unit(0.2, "cm"), type = "closed"), 
    color = "grey30", linewidth = 0.65, inherit.aes = FALSE
  ) +
  geom_point(aes(shape = Group), size = 3.5, stroke = 0.8) +
  facet_wrap(~labels, nrow = 2, ncol = 2, scales = "fixed") + 
  scale_color_manual(values = comp_cols) +
  scale_shape_manual(values = c("Blood" = 16, "Tissue" = 17)) +
  theme_bw(base_size = 11) +
  theme(
    strip.background = element_rect(fill = "#F2F2F2", color = "grey80"), 
    strip.text = element_text(face = "bold", size = 11), 
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    aspect.ratio = 1
  ) +
  labs(
    title = "Lineage Signaling Role Shift (Blood -> Tissue)",
    x = "Outgoing Interaction Strength", 
    y = "Incoming Interaction Strength"
  )

ggsave("Figure_Signaling_Role_Vectors.png", plot = p_vector_roles, width = 7, height = 7.5, dpi = 300, bg = "white")


## Cell-Specific Signaling Pathway Changes Scatter Plots
# -----------------------------------------------------------------------------
cell_types_to_plot <- lineage_levels

for (ct in cell_types_to_plot) {
  p_scatter <- netAnalysis_signalingChanges_scatter(
    cellchat.merged, 
    idents.use = ct,
    color.use = c("grey40", comp_cols["Blood"], comp_cols["Tissue"]),
    dot.alpha = 0.85, 
    show.legend = TRUE, 
    show.axes = TRUE,
    xlabel = "Outgoing Interaction Strength", 
    ylabel = "Incoming Interaction Strength", 
    font.size.title = 11, 
    font.size = 10, 
    label.size = 3.2
  ) + 
    labs(title = paste0(ct, ": Pathway Dynamics")) +
    theme_bw(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      legend.position = "bottom",
      panel.grid.minor = element_blank(),
      aspect.ratio = 1
    )
  
  ggsave(
    filename = paste0("Figure_Signaling_Change_", gsub(" ", "_", ct), ".png"), 
    plot = p_scatter, 
    width = 5.5, 
    height = 5.8, 
    dpi = 300, 
    bg = "white"
  )
}


## Differential Interaction Heatmap & Bubble Plot
# -----------------------------------------------------------------------------
png("Figure_Differential_Interaction_Heatmap.png", width = 6.5, height = 6, units = "in", res = 300)
netVisual_heatmap(
  cellchat.merged,
  comparison = c(1, 2),
  color.use = lineage_cols[levels(cellchat.merged@idents$joint)],
  title.name = "Differential Interaction Strength (Tissue vs. Blood)",
  font.size = 10
)
dev.off()

# Target index queried as explicit integer to guarantee resolution across joint idents
target_tcell_idx <- which(levels(cellchat.merged@idents$joint) == "T Cells")

p_bubble <- netVisual_bubble(
  cellchat.merged, 
  sources.use = NULL, 
  targets.use = target_tcell_idx, 
  signaling = "MHC-I",
  comparison = c(1, 2),            
  angle.x = 45,
  remove.isolate = TRUE,
  font.size = 9,
  font.size.title = 11
) +
  theme(
    axis.text.x = element_text(vjust = 1, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black")
  )

ggsave("Figure_MHC-I_Tcell_Bubble.png", plot = p_bubble, width = 6.5, height = 5.5, dpi = 300, bg = "white")


## Custom igraph Circle Plot for Differential Pathway Signaling
# -----------------------------------------------------------------------------
all.cells <- lineage_levels

get_pathway_matrix_fixed <- function(object, pathway.name, cell.names) {
  total.mat <- matrix(0, nrow = length(cell.names), ncol = length(cell.names), 
                      dimnames = list(cell.names, cell.names))
  
  interactions <- rownames(object@DB$interaction)
  pathway.pairs <- interactions[object@DB$interaction$pathway == pathway.name]
  active.pairs <- intersect(pathway.pairs, dimnames(object@net$prob)[[3]])
  
  if (length(active.pairs) > 0) {
    for (pair in active.pairs) {
      pair.mat <- object@net$prob[,, pair]
      shared.rows <- intersect(rownames(pair.mat), cell.names)
      shared.cols <- intersect(colnames(pair.mat), cell.names)
      if (length(shared.rows) > 0 && length(shared.cols) > 0) {
        total.mat[shared.rows, shared.cols] <- total.mat[shared.rows, shared.cols] + pair.mat[shared.rows, shared.cols]
      }
    }
  }
  return(total.mat)
}

target_pathway <- "MHC-I"
clean.blood  <- get_pathway_matrix_fixed(cellchat.blood, target_pathway, all.cells)
clean.tissue <- get_pathway_matrix_fixed(cellchat.tissue, target_pathway, all.cells)

matrix.diff <- clean.tissue - clean.blood
abs_diff <- abs(matrix.diff)

g <- graph_from_adjacency_matrix(abs_diff, mode = "directed", weighted = TRUE, diag = FALSE)

edge_list <- as_edgelist(g, names = TRUE)
edge_colors <- character(nrow(edge_list))

if (nrow(edge_list) > 0) {
  for (i in seq_len(nrow(edge_list))) {
    val <- matrix.diff[edge_list[i, 1], edge_list[i, 2]]
    edge_colors[i] <- if (val > 0) comp_cols["Tissue"] else if (val < 0) comp_cols["Blood"] else NA
  }
}
E(g)$color <- scales::alpha(edge_colors, 0.75)

max_abs_weight <- max(abs_diff, na.rm = TRUE)
if (!is.na(max_abs_weight) && max_abs_weight > 0) {
  E(g)$width <- 1.5 + (E(g)$weight / max_abs_weight) * 6
} else {
  E(g)$width <- 1
}

E(g)$arrow.size  <- 0.45
E(g)$arrow.width <- 1.1

# Coordinates explicitly aligned to integer node order
coord_df <- data.frame(
  name = c("Neutrophils", "NK Cells", "Monocytes", "T Cells"),
  x    = c(0, -1, 1, 0),
  y    = c(1, 0, 0, -1)
)
matched_coords <- as.matrix(coord_df[match(V(g)$name, coord_df$name), c("x", "y")])

V(g)$size         <- 36
V(g)$color        <- lineage_cols[V(g)$name]
V(g)$label        <- c("Neutrophils" = "PMN", "NK Cells" = "NK", "Monocytes" = "Mono", "T Cells" = "T")[V(g)$name]
V(g)$label.color  <- "white"
V(g)$label.font   <- 2
V(g)$label.cex    <- 1.0

png(paste0("Figure_igraph_Differential_", target_pathway, ".png"), width = 6.5, height = 6.5, units = "in", res = 300)
par(mar = c(2, 2, 4, 2), xpd = TRUE)

plot(
  g, 
  layout             = matched_coords,
  vertex.frame.color = "grey30",
  vertex.label.dist  = 0,             
  edge.curved        = 0.2,             
  main               = paste(target_pathway, "Differential (Tissue vs Blood)")
)

legend(
  "bottomright", 
  legend = c("Enriched in Tissue", "Enriched in Blood"), 
  col    = c(comp_cols["Tissue"], comp_cols["Blood"]), 
  lwd    = 3, 
  bty    = "n", 
  cex    = 0.85
)
dev.off()

# Console Verification Metrics
diff_weight_final <- cellchat.merged@net$Tissue$weight - cellchat.merged@net$Blood$weight
cat("\n--- POST-RUN EQUALIZED DIFFERENTIAL WEIGHT MATRIX (TISSUE - BLOOD) ---\n")
print(round(diff_weight_final, 4))
# ===== End of file: Figure 4 Script (Updated).R =====

# ===== Start of file: NEW CODE Data Analysis.R =====
### SETUP AND HELPER FUNCTIONS
library(Seurat)
library(CellChat)
library(Matrix)
library(patchwork)
library(dplyr)
options(stringsAsFactors = FALSE)

# Define the label mapping to standardize cell types
label_map <- c(
  "Monocyte"     = "Monocytes",
  "Neutrophils"  = "Neutrophils",
  "NK_cell"      = "NK Cells",
  "Other"        = "Unclassified",
  "T_cells"      = "T Cells"
)

# Helper function to load .h5 and .csv, align them, and standardize labels
load_sample <- function(h5_path, csv_path, sample_name) {
  counts <- Read10X_h5(h5_path)
  
  # Handle multi-modal .h5 files by extracting only Gene Expression
  if (is.list(counts)) {
    if ("Gene Expression" %in% names(counts)) {
      counts <- counts[["Gene Expression"]]
    } else {
      counts <- counts[[1]] 
    }
  }
  
  meta <- read.csv(csv_path, row.names = 1, check.names = FALSE)
  
  # Ensure barcodes match between count matrix and metadata
  common_cells <- intersect(colnames(counts), rownames(meta))
  counts <- counts[, common_cells]
  meta <- meta[common_cells, , drop = FALSE]
  
  # Group explicitly mapped cells properly, and force everything else to "Unclassified"
  meta$labels <- as.character(meta$pruned.labels)
  meta$labels[is.na(meta$labels)] <- "Other"
  meta$labels <- ifelse(meta$labels %in% names(label_map), 
                        label_map[meta$labels], 
                        "Unclassified")
  meta$labels <- as.factor(meta$labels)
  meta$labels <- droplevels(meta$labels)
  
  # Add sample name and make cell barcodes universally unique
  meta$Sample_name <- sample_name
  colnames(counts) <- paste0(sample_name, "_", colnames(counts))
  rownames(meta) <- paste0(sample_name, "_", rownames(meta))
  
  return(list(counts = counts, meta = meta))
}

# Define base directory
base_dir <- "I:/Zach's Lab Stuff (Migrated)/Experuments (Migrated)/X031 PJICranio scRNA-seq/Cell Annotation/"

### 1. LOAD DATA
# Blood Samples (All 3)
b1 <- load_sample(paste0(base_dir, "PJI 1 Blood.h5"), paste0(base_dir, "PJI1B_main.csv"), "Pt_1")
b2 <- load_sample(paste0(base_dir, "PJI 2 Blood.h5"), paste0(base_dir, "PJI2B_main.csv"), "Pt_2")
b5 <- load_sample(paste0(base_dir, "PJI 5 Blood.h5"), paste0(base_dir, "PJI5B_main.csv"), "Pt_3")

# Tissue Samples (Excluding Pt 1 due to bone marrow contamination)
t2 <- load_sample(paste0(base_dir, "PJI 2 Tissue.h5"), paste0(base_dir, "PJI2T_main.csv"), "Pt_2")
t5 <- load_sample(paste0(base_dir, "PJI 5 Tissue.h5"), paste0(base_dir, "PJI5T_main.csv"), "Pt_3")


### 2. POOLED BLOOD ANALYSIS
counts_blood <- cbind(b1$counts, b2$counts, b5$counts)
meta_blood <- rbind(b1$meta, b2$meta, b5$meta)

# Passed sparse matrix directly to prevent RAM overload
cellchat.blood <- createCellChat(object = counts_blood, meta = meta_blood, group.by = "labels")
cellchat.blood@DB <- subsetDB(CellChatDB.human)
cellchat.blood <- subsetData(cellchat.blood)

future::plan("multisession", workers = 2) 
# Added do.fast = FALSE to bypass the presto package requirement
cellchat.blood <- identifyOverExpressedGenes(cellchat.blood, do.fast = FALSE)
cellchat.blood <- identifyOverExpressedInteractions(cellchat.blood)

options(future.globals.maxSize = 1500 * 1024^2) 

cellchat.blood <- computeCommunProb(cellchat.blood, type = "triMean", raw.use = TRUE)
cellchat.blood <- filterCommunication(cellchat.blood, min.cells = 50)
cellchat.blood <- computeCommunProbPathway(cellchat.blood)
cellchat.blood <- aggregateNet(cellchat.blood)
cellchat.blood <- netAnalysis_computeCentrality(cellchat.blood, slot.name = "netP")

saveRDS(cellchat.blood, file = "PJI_Blood_CellChat_v2.rds")


### 3. POOLED TISSUE ANALYSIS
counts_tissue <- cbind(t2$counts, t5$counts)
meta_tissue <- rbind(t2$meta, t5$meta)

cellchat.tissue <- createCellChat(object = counts_tissue, meta = meta_tissue, group.by = "labels")
cellchat.tissue@DB <- subsetDB(CellChatDB.human)
cellchat.tissue <- subsetData(cellchat.tissue)

cellchat.tissue <- identifyOverExpressedGenes(cellchat.tissue, do.fast = FALSE)
cellchat.tissue <- identifyOverExpressedInteractions(cellchat.tissue)

cellchat.tissue <- computeCommunProb(cellchat.tissue, type = "triMean", raw.use = TRUE)
cellchat.tissue <- filterCommunication(cellchat.tissue, min.cells = 50)
cellchat.tissue <- computeCommunProbPathway(cellchat.tissue)
cellchat.tissue <- aggregateNet(cellchat.tissue)
cellchat.tissue <- netAnalysis_computeCentrality(cellchat.tissue, slot.name = "netP")

saveRDS(cellchat.tissue, file = "PJI_Tissue_CellChat_v2.rds")


### 4. MERGED MASTER OBJECT (BLOOD VS TISSUE)
all.levels <- union(levels(cellchat.blood@idents), levels(cellchat.tissue@idents))
cellchat.blood_lifted <- liftCellChat(cellchat.blood, group.new = all.levels)
cellchat.tissue_lifted <- liftCellChat(cellchat.tissue, group.new = all.levels)

object.list <- list(Blood = cellchat.blood_lifted, Tissue = cellchat.tissue_lifted)

# FIXED: Added cell.prefix = TRUE to prevent barcode overlap between blood and tissue
cellchat.merged <- mergeCellChat(object.list, add.names = names(object.list), cell.prefix = TRUE)

saveRDS(cellchat.merged, file = "PJI_Merged_CellChat_v2.rds")


### 5. DONOR-LEVEL SENSITIVITY ANALYSIS (REVIEWER 2 REQUEST)

# Run Pt 2 Tissue (PJI 2) - Standard Filtering
cellchat.pt2 <- createCellChat(object = t2$counts, meta = t2$meta, group.by = "labels")
cellchat.pt2@DB <- subsetDB(CellChatDB.human)
cellchat.pt2 <- subsetData(cellchat.pt2) 
cellchat.pt2 <- identifyOverExpressedGenes(cellchat.pt2, do.fast = FALSE)
cellchat.pt2 <- identifyOverExpressedInteractions(cellchat.pt2)
cellchat.pt2 <- computeCommunProb(cellchat.pt2, type = "triMean", raw.use = TRUE)
cellchat.pt2 <- filterCommunication(cellchat.pt2, min.cells = 20) # Standard filter for Pt 2
cellchat.pt2 <- computeCommunProbPathway(cellchat.pt2)
cellchat.pt2 <- aggregateNet(cellchat.pt2)
saveRDS(cellchat.pt2, file = "PJI_Pt2_Tissue.rds")

# Run Pt 3 Tissue (PJI 5) - Standard Filtering
cellchat.pt5 <- createCellChat(object = t5$counts, meta = t5$meta, group.by = "labels")
cellchat.pt5@DB <- subsetDB(CellChatDB.human)
cellchat.pt5 <- subsetData(cellchat.pt5) 
cellchat.pt5 <- identifyOverExpressedGenes(cellchat.pt5, do.fast = FALSE)
cellchat.pt5 <- identifyOverExpressedInteractions(cellchat.pt5)
cellchat.pt5 <- computeCommunProb(cellchat.pt5, type = "triMean", raw.use = TRUE)
cellchat.pt5 <- filterCommunication(cellchat.pt5, min.cells = 10) # Standard filter for Pt 3
cellchat.pt5 <- computeCommunProbPathway(cellchat.pt5)
cellchat.pt5 <- aggregateNet(cellchat.pt5)
saveRDS(cellchat.pt5, file = "PJI_Pt3_Tissue.rds")

# Run Pt 3 Tissue (PJI 5) - UNFILTERED (To rescue pathways suppressed by low cell counts)
cellchat.pt5_unfiltered <- createCellChat(object = t5$counts, meta = t5$meta, group.by = "labels")
cellchat.pt5_unfiltered@DB <- subsetDB(CellChatDB.human)
cellchat.pt5_unfiltered <- subsetData(cellchat.pt5_unfiltered) 
cellchat.pt5_unfiltered <- identifyOverExpressedGenes(cellchat.pt5_unfiltered, do.fast = FALSE)
cellchat.pt5_unfiltered <- identifyOverExpressedInteractions(cellchat.pt5_unfiltered)
cellchat.pt5_unfiltered <- computeCommunProb(cellchat.pt5_unfiltered, type = "triMean", raw.use = TRUE)
cellchat.pt5_unfiltered <- filterCommunication(cellchat.pt5_unfiltered, min.cells = 0) # NO FILTER
cellchat.pt5_unfiltered <- computeCommunProbPathway(cellchat.pt5_unfiltered)

# Evaluate and Categorize Conserved Pathways
pt2_pathways <- cellchat.pt2@netP$pathways
pt5_pathways <- cellchat.pt5@netP$pathways
pt5_unfiltered_pathways <- cellchat.pt5_unfiltered@netP$pathways

conserved_standard <- intersect(pt2_pathways, pt5_pathways)
conserved_unfiltered <- intersect(pt2_pathways, pt5_unfiltered_pathways)
rescued_pathways <- setdiff(conserved_unfiltered, conserved_standard)

# Identify major pathways driven exclusively by Patient 2 (Pseudoreplication flags)
missing_in_pt3 <- setdiff(pt2_pathways, conserved_unfiltered)
pseudoreplication_flags <- intersect(missing_in_pt3, c("SPP1", "FN1"))

# Format and Print Output for the Reviewer Rebuttal
cat("\n======================================================\n")
cat("DONOR-LEVEL SENSITIVITY ANALYSIS RESULTS (REVIEWER 2)\n")
cat("======================================================\n\n")

cat("1. ROBUSTLY CONSERVED PATHWAYS (STANDARD FILTERING):\n")
cat("These pathways were active in BOTH tissue donors independently using standard minimum cell thresholds.\n")
print(conserved_standard)
cat("\n")

cat("2. RESCUED PATHWAYS (UNFILTERED):\n")
cat("These pathways are biologically present in both donors, but dropped from Pt 3 during standard filtering due to extremely low sender/receiver cell counts (e.g., T/NK cells). Detected when 'min.cells = 0'.\n")
print(rescued_pathways)
cat("\n")

cat("3. PSEUDOREPLICATION WARNING (DRIVEN BY PT 2 ONLY):\n")
cat("These specific pathways were completely absent in Pt 3 even without filtering, indicating they are donor-specific artifacts in the pooled dataset.\n")
print(pseudoreplication_flags)
cat("\n======================================================\n")
# ===== End of file: NEW CODE Data Analysis.R =====

# ===== Start of file: temp1.R =====
# =============================================================================
# PAIRED PSEUDOBULK DESeq2 & VOLCANO PLOTS: CD4+ AND CD8+ T CELLS
# Standardized styling with white label halos for manuscript presentation
# =============================================================================
library(Seurat)
library(DESeq2)
library(dplyr)
library(tibble)
library(ggplot2)
library(ggrepel)

# =============================================================================
# INJECT FINE LABELS INTO SEURAT METADATA
# =============================================================================
library(dplyr)
library(Seurat)

base_dir <- "C:/Users/zachary.vanroy.UNMC_DOMAIN/OneDrive - University of Nebraska Medical Center/Zach's Lab Stuff (Migrated)/Experuments (Migrated)/X031 PJICranio scRNA-seq/Cell Annotation/"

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

# 1. Join layers for Seurat v5 assay compatibility
DefaultAssay(pji_seurat) <- "RNA"
if (inherits(pji_seurat[["RNA"]], "Assay5")) {
  pji_seurat[["RNA"]] <- JoinLayers(pji_seurat[["RNA"]])
}

# 2. Helper function for Paired Pseudobulk + DESeq2 + Standardized Volcano
run_paired_pseudobulk_volcano <- function(seurat_obj,
                                          lineage_pattern,
                                          lineage_title,
                                          output_prefix,
                                          top_n_up = 12,
                                          top_n_down = 12) {
  
  cat(paste0("\n>>> Processing ", lineage_title, " <<<\n"))
  
  # --- Step A: Subset cells by fine_labels pattern ---
  target_barcodes <- rownames(seurat_obj@meta.data)[
    grepl(lineage_pattern, seurat_obj$fine_labels, ignore.case = TRUE) &
      !is.na(seurat_obj$fine_labels)
  ]
  cat("Total cells identified:", length(target_barcodes), "\n")
  sub_obj <- subset(seurat_obj, cells = target_barcodes)
  
  # --- Step B: Parse and filter matched donors ---
  meta <- sub_obj@meta.data
  if ("Sample_name" %in% colnames(meta)) {
    donor_col <- "Sample_name"
  } else if ("Patient" %in% colnames(meta)) {
    donor_col <- "Patient"
  } else {
    meta$Donor_Derived <- sub("^[BT]_", "", sub("_[ACGT]+-\\d+$", "", rownames(meta)))
    sub_obj$Donor_Derived <- meta$Donor_Derived
    donor_col <- "Donor_Derived"
  }
  sub_obj$Donor <- as.character(sub_obj@meta.data[[donor_col]])
  
  matched_donors <- sub_obj@meta.data %>%
    group_by(Donor) %>%
    summarise(n_compartments = n_distinct(Compartment), .groups = "drop") %>%
    filter(n_compartments == 2) %>%
    pull(Donor)
  
  cat("Matched donors with cells in both compartments:", paste(matched_donors, collapse = ", "), "\n")
  sub_matched <- subset(sub_obj, subset = Donor %in% matched_donors)
  sub_matched$Sample_Run <- paste(sub_matched$Donor, sub_matched$Compartment, sep = "_")
  
  cat("Library distribution:\n")
  print(table(Donor = sub_matched$Donor, Compartment = sub_matched$Compartment))
  
  # --- Step C: Aggregate counts via matrix multiplication ---
  raw_counts <- GetAssayData(sub_matched, assay = "RNA", layer = "counts")
  sample_factor <- factor(sub_matched$Sample_Run)
  design_mat <- model.matrix(~ 0 + sample_factor)
  colnames(design_mat) <- levels(sample_factor)
  
  pb_counts <- as.matrix(raw_counts %*% design_mat)
  keep_genes <- rowSums(pb_counts >= 10) >= 2
  pb_filtered <- pb_counts[keep_genes, ]
  cat("Genes passing expression filter:", nrow(pb_filtered), "\n")
  
  # --- Step D: Construct colData and run DESeq2 (~ Donor + Compartment) ---
  sample_meta <- sub_matched@meta.data %>%
    dplyr::select(Sample_Run, Donor, Compartment) %>%
    distinct() %>%
    as.data.frame()
  
  rownames(sample_meta) <- NULL
  sample_meta <- sample_meta %>% column_to_rownames("Sample_Run")
  sample_meta <- sample_meta[colnames(pb_filtered), , drop = FALSE]
  sample_meta$Donor <- factor(sample_meta$Donor)
  sample_meta$Compartment <- factor(sample_meta$Compartment, levels = c("Blood", "Tissue"))
  
  dds <- DESeqDataSetFromMatrix(
    countData = round(pb_filtered),
    colData = sample_meta,
    design = ~ Donor + Compartment
  )
  
  dds <- DESeq(dds)
  res <- results(dds, contrast = c("Compartment", "Tissue", "Blood"))
  res_df <- as.data.frame(res) %>%
    rownames_to_column("Gene") %>%
    arrange(padj)
  
  csv_file <- paste0("DESeq2_", output_prefix, "_Matched_Donors_Tissue_vs_Blood.csv")
  write.csv(res_df, csv_file, row.names = FALSE)
  cat("Saved results table to:", csv_file, "\n")
  
  # --- Step E: Standardized Volcano Plot with White Halos ---
  res_plot <- res_df %>%
    filter(!is.na(padj)) %>%
    mutate(
      neg_log10_padj = -log10(padj),
      Significance = case_when(
        padj < 0.05 & log2FoldChange >= 1.0  ~ "Upregulated in Tissue",
        padj < 0.05 & log2FoldChange <= -1.0 ~ "Enriched in Blood",
        TRUE ~ "NS"
      )
    )
  
  top_up <- res_plot %>%
    filter(Significance == "Upregulated in Tissue") %>%
    slice_max(order_by = abs(log2FoldChange), n = top_n_up)
  
  top_down <- res_plot %>%
    filter(Significance == "Enriched in Blood") %>%
    slice_max(order_by = abs(log2FoldChange), n = top_n_down)
  
  genes_to_label <- bind_rows(top_up, top_down)
  
  p_volcano <- ggplot(res_plot, aes(x = log2FoldChange, y = neg_log10_padj)) +
    geom_point(aes(color = Significance), alpha = 0.75, size = 2.2) +
    scale_color_manual(
      values = c(
        "Upregulated in Tissue" = "#800026",
        "Enriched in Blood"     = "#1F78B4",
        "NS"                    = "grey75"
      )
    ) +
    geom_vline(xintercept = c(-1.0, 1.0), linetype = "dashed", color = "grey40", linewidth = 0.6) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40", linewidth = 0.6) +
    geom_text_repel(
      data = genes_to_label,
      aes(label = Gene),
      size = 3.8,
      fontface = "bold",
      color = "black",
      bg.color = "white",       # White halo background
      bg.r = 0.15,             # Radius of the white border
      max.overlaps = 35,
      box.padding = 0.4,
      point.padding = 0.3,
      segment.color = "grey30",
      segment.linewidth = 0.5
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey30", margin = margin(b = 8)),
      legend.position = "right",
      legend.title = element_text(face = "bold", size = 10),
      panel.border = element_rect(color = "#222222", fill = NA, linewidth = 0.8)
    ) +
    labs(
      title = paste0(lineage_title, ": Tissue vs. Blood (Matched Donors)"),
      subtitle = "Paired pseudobulk DESeq2 (~ Donor + Compartment)",
      x = expression(Log[2]~Fold~Change~(Tissue~vs.~Blood)),
      y = expression(-Log[10]~Adjusted~italic(P)-value)
    )
  
  png_file <- paste0("Figure_", output_prefix, "_Matched_Pseudobulk_Volcano.png")
  ggsave(png_file, plot = p_volcano, width = 8.5, height = 6.5, dpi = 300, bg = "white")
  cat("Saved volcano plot to:", png_file, "\n")
  
  return(list(results = res_df, plot = p_volcano))
}

# -----------------------------------------------------------------------------
# EXECUTE FOR BOTH CD8+ AND CD4+ T CELLS
# -----------------------------------------------------------------------------
cd8_output <- run_paired_pseudobulk_volcano(
  seurat_obj = pji_seurat,
  lineage_pattern = "CD8",
  lineage_title = "CD8+ T Cells",
  output_prefix = "CD8",
  top_n_up = 10,
  top_n_down = 10
)

cd4_output <- run_paired_pseudobulk_volcano(
  seurat_obj = pji_seurat,
  lineage_pattern = "CD4",
  lineage_title = "CD4+ T Cells",
  output_prefix = "CD4",
  top_n_up = 12,
  top_n_down = 12
)
# ===== End of file: temp1.R =====

# ===== Start of file: temp2.R =====
# =============================================================================
# PAIRED PSEUDOBULK DESeq2: CD4+ T CELLS (MATCHED DONORS: BLOOD VS TISSUE)
# =============================================================================
library(Seurat)
library(DESeq2)
library(dplyr)
library(tibble)
library(ggplot2)
library(ggrepel)

# 1. Ensure raw counts are joined for Seurat v5 assay compatibility
DefaultAssay(pji_seurat) <- "RNA"
if (inherits(pji_seurat[["RNA"]], "Assay5")) {
  pji_seurat[["RNA"]] <- JoinLayers(pji_seurat[["RNA"]])
}

# 2. Subset CD4+ T cells strictly by reference fine_labels
cd4_barcodes <- rownames(pji_seurat@meta.data)[
  grepl("CD4", pji_seurat$fine_labels, ignore.case = TRUE) &
    !is.na(pji_seurat$fine_labels)
]

cat("Total CD4 cells identified by fine labels:", length(cd4_barcodes), "\n")
cd4_matched <- subset(pji_seurat, cells = cd4_barcodes)

# 3. Standardize donor identifier
meta_cd4 <- cd4_matched@meta.data
if ("Sample_name" %in% colnames(meta_cd4)) {
  donor_col <- "Sample_name"
} else if ("Patient" %in% colnames(meta_cd4)) {
  donor_col <- "Patient"
} else {
  meta_cd4$Donor_Derived <- sub("^[BT]_", "", sub("_[ACGT]+-\\d+$", "", rownames(meta_cd4)))
  cd4_matched$Donor_Derived <- meta_cd4$Donor_Derived
  donor_col <- "Donor_Derived"
}

cd4_matched$Donor <- as.character(cd4_matched@meta.data[[donor_col]])

# 4. Filter for donors present in BOTH Blood and Tissue
matched_donors <- cd4_matched@meta.data %>%
  group_by(Donor) %>%
  summarise(n_compartments = n_distinct(Compartment), .groups = "drop") %>%
  filter(n_compartments == 2) %>%
  pull(Donor)

cat("Matched donors with CD4 cells in both compartments:\n", paste(matched_donors, collapse = ", "), "\n")
cd4_matched <- subset(cd4_matched, subset = Donor %in% matched_donors)

# Define unique sample run string
cd4_matched$Sample_Run <- paste(cd4_matched$Donor, cd4_matched$Compartment, sep = "_")

cat("\nCD4 cell counts per matched library:\n")
print(table(Donor = cd4_matched$Donor, Compartment = cd4_matched$Compartment))

# 5. Deterministic Matrix Aggregation (Base matrix multiplication)
raw_counts <- GetAssayData(cd4_matched, assay = "RNA", layer = "counts")
sample_factor <- factor(cd4_matched$Sample_Run)
design_mat <- model.matrix(~ 0 + sample_factor)
colnames(design_mat) <- levels(sample_factor)

pb_counts_cd4 <- as.matrix(raw_counts %*% design_mat)

# Filter low-count transcripts
keep_genes <- rowSums(pb_counts_cd4 >= 10) >= 2
pb_filtered <- pb_counts_cd4[keep_genes, ]
cat("Genes passing filter in CD4 compartment:", nrow(pb_filtered), "\n")

# 6. Build Paired Sample ColData
sample_meta <- cd4_matched@meta.data %>%
  dplyr::select(Sample_Run, Donor, Compartment) %>%
  distinct() %>%
  as.data.frame()

rownames(sample_meta) <- NULL
sample_meta <- sample_meta %>% column_to_rownames("Sample_Run")
sample_meta <- sample_meta[colnames(pb_filtered), , drop = FALSE]

sample_meta$Donor <- factor(sample_meta$Donor)
sample_meta$Compartment <- factor(sample_meta$Compartment, levels = c("Blood", "Tissue"))

cat("\nDesign ColData for Paired CD4 DESeq2:\n")
print(sample_meta)

# 7. Run Paired DESeq2 Design: ~ Donor + Compartment
dds_cd4_paired <- DESeqDataSetFromMatrix(
  countData = round(pb_filtered),
  colData = sample_meta,
  design = ~ Donor + Compartment
)

dds_cd4_paired <- DESeq(dds_cd4_paired)
res_cd4_paired <- results(dds_cd4_paired, contrast = c("Compartment", "Tissue", "Blood"))
res_cd4_df <- as.data.frame(res_cd4_paired) %>%
  rownames_to_column("Gene") %>%
  arrange(padj)

write.csv(res_cd4_df, "DESeq2_CD4_Matched_Donors_Tissue_vs_Blood.csv", row.names = FALSE)

cat("\nTop 20 Differentially Expressed Genes in Matched CD4 T Cells:\n")
print(head(res_cd4_df[, c("Gene", "baseMean", "log2FoldChange", "pvalue", "padj")], 20))

# -----------------------------------------------------------------------------
# 8. PUBLICATION VOLCANO PLOT (MATCHED CD4 PAIRS)
# -----------------------------------------------------------------------------
res_plot <- res_cd4_df %>%
  filter(!is.na(padj)) %>%
  mutate(
    neg_log10_padj = -log10(padj),
    Significance = case_when(
      padj < 0.05 & log2FoldChange >= 1.0  ~ "Upregulated in Tissue",
      padj < 0.05 & log2FoldChange <= -1.0 ~ "Enriched in Blood",
      TRUE ~ "NS"
    )
  )

top_up <- res_plot %>%
  filter(Significance == "Upregulated in Tissue") %>%
  slice_max(order_by = abs(log2FoldChange), n = 12)

top_down <- res_plot %>%
  filter(Significance == "Enriched in Blood") %>%
  slice_max(order_by = abs(log2FoldChange), n = 12)

genes_to_label <- bind_rows(top_up, top_down)

p_volcano_cd4 <- ggplot(res_plot, aes(x = log2FoldChange, y = neg_log10_padj)) +
  geom_point(aes(color = Significance), alpha = 0.8, size = 2.2) +
  scale_color_manual(
    values = c(
      "Upregulated in Tissue" = "#800026",
      "Enriched in Blood"     = "#1F78B4",
      "NS"                    = "grey75"
    )
  ) +
  geom_vline(xintercept = c(-1.0, 1.0), linetype = "dashed", color = "grey40", linewidth = 0.6) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40", linewidth = 0.6) +
  geom_text_repel(
    data = genes_to_label,
    aes(label = Gene),
    size = 3.8,
    fontface = "bold",
    max.overlaps = 30,
    box.padding = 0.4,
    point.padding = 0.3,
    segment.color = "grey30",
    segment.linewidth = 0.5
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey30", margin = margin(b = 8)),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 10),
    panel.border = element_rect(color = "#222222", fill = NA, linewidth = 0.8)
  ) +
  labs(
    title = "CD4+ T Cells: Tissue vs. Blood (Matched Donors)",
    subtitle = "Paired pseudobulk DESeq2 (~ Donor + Compartment)",
    x = expression(Log[2]~Fold~Change~(Tissue~vs.~Blood)),
    y = expression(-Log[10]~Adjusted~italic(P)-value)
  )

ggsave("Figure_CD4_Matched_Pseudobulk_Volcano.png", plot = p_volcano_cd4, width = 8.5, height = 6.5, dpi = 300, bg = "white")
cat("Matched CD4 volcano plot saved to Figure_CD4_Matched_Pseudobulk_Volcano.png\n")
# ===== End of file: temp2.R =====

# ===== Start of file: temp3.R =====
# =============================================================================
# PAIRED PSEUDOBULK DESeq2: NEUTROPHILS (MATCHED DONORS: BLOOD VS TISSUE)
# Runs paired ~ Donor + Compartment on fine-annotated PMNs
# =============================================================================
library(Seurat)
library(DESeq2)
library(dplyr)
library(tibble)
library(ggplot2)
library(ggrepel)

# 1. Join layers for Seurat v5 assay compatibility
DefaultAssay(pji_seurat) <- "RNA"
if (inherits(pji_seurat[["RNA"]], "Assay5")) {
  pji_seurat[["RNA"]] <- JoinLayers(pji_seurat[["RNA"]])
}

# 2. Subset Neutrophils strictly using fine/canonical labels
pmn_col <- if ("fine_cell_type" %in% colnames(pji_seurat@meta.data)) "fine_cell_type" else "labels"

pmn_barcodes <- rownames(pji_seurat@meta.data)[
  grepl("neutro", pji_seurat@meta.data[[pmn_col]], ignore.case = TRUE) &
    !is.na(pji_seurat@meta.data[[pmn_col]])
]

cat("Total PMNs identified:", length(pmn_barcodes), "\n")
pmn_obj <- subset(pji_seurat, cells = pmn_barcodes)

# 3. Standardize donor identifier
meta_pmn <- pmn_obj@meta.data
if ("Sample_name" %in% colnames(meta_pmn)) {
  donor_col <- "Sample_name"
} else if ("Patient" %in% colnames(meta_pmn)) {
  donor_col <- "Patient"
} else {
  meta_pmn$Donor_Derived <- sub("^[BT]_", "", sub("_[ACGT]+-\\d+$", "", rownames(meta_pmn)))
  pmn_obj$Donor_Derived <- meta_pmn$Donor_Derived
  donor_col <- "Donor_Derived"
}

pmn_obj$Donor <- as.character(pmn_obj@meta.data[[donor_col]])

# 4. Filter for donors present in BOTH Blood and Tissue
matched_donors <- pmn_obj@meta.data %>%
  group_by(Donor) %>%
  summarise(n_compartments = n_distinct(Compartment), .groups = "drop") %>%
  filter(n_compartments == 2) %>%
  pull(Donor)

cat("Matched donors with PMNs in both compartments:\n", paste(matched_donors, collapse = ", "), "\n")
pmn_matched <- subset(pmn_obj, subset = Donor %in% matched_donors)

# Define unique sample run string
pmn_matched$Sample_Run <- paste(pmn_matched$Donor, pmn_matched$Compartment, sep = "_")

cat("\nPMN cell counts per matched library:\n")
print(table(Donor = pmn_matched$Donor, Compartment = pmn_matched$Compartment))

# 5. Deterministic Matrix Aggregation (Base matrix multiplication)
raw_counts <- GetAssayData(pmn_matched, assay = "RNA", layer = "counts")
sample_factor <- factor(pmn_matched$Sample_Run)
design_mat <- model.matrix(~ 0 + sample_factor)
colnames(design_mat) <- levels(sample_factor)

pb_counts_pmn <- as.matrix(raw_counts %*% design_mat)

# Filter low-count transcripts
keep_genes <- rowSums(pb_counts_pmn >= 10) >= 2
pb_filtered <- pb_counts_pmn[keep_genes, ]
cat("Genes passing filter in PMN compartment:", nrow(pb_filtered), "\n")

# 6. Build Paired Sample ColData
sample_meta <- pmn_matched@meta.data %>%
  dplyr::select(Sample_Run, Donor, Compartment) %>%
  distinct() %>%
  as.data.frame()

rownames(sample_meta) <- NULL
sample_meta <- sample_meta %>% column_to_rownames("Sample_Run")
sample_meta <- sample_meta[colnames(pb_filtered), , drop = FALSE]

sample_meta$Donor <- factor(sample_meta$Donor)
sample_meta$Compartment <- factor(sample_meta$Compartment, levels = c("Blood", "Tissue"))

cat("\nDesign ColData for Paired PMN DESeq2:\n")
print(sample_meta)

# 7. Run Paired DESeq2 Design: ~ Donor + Compartment
dds_pmn_paired <- DESeqDataSetFromMatrix(
  countData = round(pb_filtered),
  colData = sample_meta,
  design = ~ Donor + Compartment
)

dds_pmn_paired <- DESeq(dds_pmn_paired)
res_pmn_paired <- results(dds_pmn_paired, contrast = c("Compartment", "Tissue", "Blood"))
res_pmn_df <- as.data.frame(res_pmn_paired) %>%
  rownames_to_column("Gene") %>%
  arrange(padj)

write.csv(res_pmn_df, "DESeq2_PMN_Matched_Donors_Tissue_vs_Blood.csv", row.names = FALSE)

cat("\nTop 25 Differentially Expressed Genes in Matched PMNs:\n")
print(head(res_pmn_df[, c("Gene", "baseMean", "log2FoldChange", "pvalue", "padj")], 25))

# -----------------------------------------------------------------------------
# 8. PUBLICATION VOLCANO PLOT (MATCHED PMN PAIRS)
# -----------------------------------------------------------------------------
res_plot <- res_pmn_df %>%
  filter(!is.na(padj)) %>%
  mutate(
    neg_log10_padj = -log10(padj),
    Significance = case_when(
      padj < 0.05 & log2FoldChange >= 1.0  ~ "Upregulated in Tissue",
      padj < 0.05 & log2FoldChange <= -1.0 ~ "Enriched in Blood",
      TRUE ~ "NS"
    )
  )

top_up <- res_plot %>%
  filter(Significance == "Upregulated in Tissue") %>%
  slice_max(order_by = abs(log2FoldChange), n = 12)

top_down <- res_plot %>%
  filter(Significance == "Enriched in Blood") %>%
  slice_max(order_by = abs(log2FoldChange), n = 12)

genes_to_label <- bind_rows(top_up, top_down)

p_volcano_pmn <- ggplot(res_plot, aes(x = log2FoldChange, y = neg_log10_padj)) +
  geom_point(aes(color = Significance), alpha = 0.7, size = 2.0) +
  scale_color_manual(
    values = c(
      "Upregulated in Tissue" = "#800026",
      "Enriched in Blood"     = "#1F78B4",
      "NS"                    = "grey75"
    )
  ) +
  geom_vline(xintercept = c(-1.0, 1.0), linetype = "dashed", color = "grey40", linewidth = 0.6) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40", linewidth = 0.6) +
  geom_text_repel(
    data = genes_to_label,
    aes(label = Gene),
    size = 3.8,
    fontface = "bold",
    max.overlaps = 30,
    box.padding = 0.4,
    point.padding = 0.3,
    segment.color = "grey30",
    segment.linewidth = 0.5
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "grey30", margin = margin(b = 8)),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 10),
    panel.border = element_rect(color = "#222222", fill = NA, linewidth = 0.8)
  ) +
  labs(
    title = "Neutrophils: Tissue vs. Blood (Matched Donors)",
    subtitle = "Paired pseudobulk DESeq2 (~ Donor + Compartment)",
    x = expression(Log[2]~Fold~Change~(Tissue~vs.~Blood)),
    y = expression(-Log[10]~Adjusted~italic(P)-value)
  )

ggsave("Figure_PMN_Matched_Pseudobulk_Volcano.png", plot = p_volcano_pmn, width = 8.5, height = 6.5, dpi = 300, bg = "white")
cat("Matched PMN volcano plot saved to Figure_PMN_Matched_Pseudobulk_Volcano.png\n")
# ===== End of file: temp3.R =====

# ===== Start of file: temp4.R =====
# =============================================================================
# STANDALONE VERTICAL MHC-I VS. MHC-II DOTPLOT
# Orientation: Genes on Y-axis (Faceted by Class), Lineages on X-axis (Faceted by Compartment)
# =============================================================================
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
})

DefaultAssay(pji_seurat) <- "RNA"
if (inherits(pji_seurat[["RNA"]], "Assay5")) {
  pji_seurat[["RNA"]] <- JoinLayers(pji_seurat[["RNA"]])
}

# 1. Complete ordered coding HLA loci (excluding antisense non-coding RNAs)
mhc1_ordered <- c("HLA-A", "HLA-B", "HLA-C", "B2M", "HLA-E", "HLA-F", "HLA-G")

mhc2_ordered <- c(
  # DR
  "HLA-DRA", "HLA-DRB1", "HLA-DRB5",
  # DQ
  "HLA-DQA1", "HLA-DQB1", "HLA-DQA2", "HLA-DQB2",
  # DP
  "HLA-DPA1", "HLA-DPB1",
  # Chaperones & Invariant Chain
  "HLA-DMA", "HLA-DMB", "HLA-DOA", "HLA-DOB", "CD74"
)

mhc1_valid <- intersect(mhc1_ordered, rownames(pji_seurat))
mhc2_valid <- intersect(mhc2_ordered, rownames(pji_seurat))

mhc_annotation <- bind_rows(
  tibble(Gene = mhc1_valid, Class = "MHC-I Machinery"),
  tibble(Gene = mhc2_valid, Class = "MHC-II Machinery")
) %>%
  mutate(
    Class = factor(Class, levels = c("MHC-I Machinery", "MHC-II Machinery")),
    # Reverse order so the top gene in each class appears at the top of the y-axis
    Gene = factor(Gene, levels = rev(c(mhc1_valid, mhc2_valid)))
  )

# 2. Lineage definition
fine_col <- if ("fine_labels" %in% colnames(pji_seurat@meta.data)) {
  "fine_labels"
} else if ("fine_cell_type" %in% colnames(pji_seurat@meta.data)) {
  "fine_cell_type"
} else {
  "labels"
}

pji_seurat$DotPlot_Lineage <- case_when(
  grepl("CD4", pji_seurat@meta.data[[fine_col]], ignore.case = TRUE) ~ "CD4+ T Cells",
  grepl("CD8", pji_seurat@meta.data[[fine_col]], ignore.case = TRUE) ~ "CD8+ T Cells",
  grepl("neutro", pji_seurat$labels, ignore.case = TRUE)             ~ "Neutrophils",
  grepl("mono", pji_seurat$labels, ignore.case = TRUE)               ~ "Monocytes",
  grepl("NK", pji_seurat$labels, ignore.case = TRUE)                 ~ "NK Cells",
  TRUE ~ NA_character_
)

pji_seurat$Clean_Compartment <- factor(
  as.character(pji_seurat$Compartment),
  levels = c("Blood", "Tissue"),
  labels = c("Peripheral Blood", "Synovial Tissue")
)

valid_cells <- rownames(pji_seurat@meta.data)[
  !is.na(pji_seurat$DotPlot_Lineage) & !is.na(pji_seurat$Clean_Compartment)
]
sub_obj <- subset(pji_seurat, cells = valid_cells)

# 3. Direct sparse extraction
all_features <- as.character(mhc_annotation$Gene)
fetch_df <- FetchData(sub_obj, vars = c(all_features, "DotPlot_Lineage", "Clean_Compartment"))

lineage_order <- c("Neutrophils", "Monocytes", "CD4+ T Cells", "CD8+ T Cells", "NK Cells")

plot_df <- fetch_df %>%
  pivot_longer(
    cols = all_of(all_features),
    names_to = "Gene",
    values_to = "Expression"
  ) %>%
  group_by(DotPlot_Lineage, Clean_Compartment, Gene) %>%
  summarise(
    PctExpressing = mean(Expression > 0) * 100,
    MeanExpression = mean(Expression),
    .groups = "drop"
  ) %>%
  inner_join(mhc_annotation, by = "Gene") %>%
  mutate(
    DotPlot_Lineage = factor(DotPlot_Lineage, levels = lineage_order),
    Clean_Compartment = factor(Clean_Compartment, levels = c("Peripheral Blood", "Synovial Tissue")),
    Gene = factor(Gene, levels = levels(mhc_annotation$Gene))
  )

max_expr_val <- ceiling(max(plot_df$MeanExpression, na.rm = TRUE))

# 4. Render Vertical DotPlot
p_mhc_vertical <- ggplot(plot_df, aes(x = DotPlot_Lineage, y = Gene)) +
  geom_point(
    aes(size = PctExpressing, color = MeanExpression),
    alpha = 0.95
  ) +
  facet_grid(
    Class ~ Clean_Compartment,
    scales = "free_y",
    space = "free_y"
  ) +
  scale_color_viridis_c(
    option = "plasma",
    direction = 1,
    name = "Avg Expression",
    limits = c(0, max_expr_val)
  ) +
  scale_size_continuous(
    limits = c(0, 100),
    range = c(0.8, 6.5),
    name = "% Expressing",
    breaks = c(25, 50, 75, 100)
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 40, hjust = 1, face = "bold", color = "#222222", size = 9.5),
    axis.text.y = element_text(face = "bold", color = "#222222", size = 9.5),
    axis.title = element_blank(),
    panel.border = element_rect(color = "#222222", fill = NA, linewidth = 0.7),
    panel.grid.major = element_line(color = "#F0F0F0", linewidth = 0.35),
    strip.background = element_rect(fill = "#EFEFEF", color = "#222222", linewidth = 0.7),
    strip.text = element_text(face = "bold", size = 10.5, color = "#222222"),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 9),
    legend.key = element_blank(),
    plot.title = element_text(face = "bold", size = 13, hjust = 0.5),
    plot.subtitle = element_text(size = 10, color = "grey30", hjust = 0.5, margin = margin(b = 8)),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 10)
  ) +
  labs(
    title = "MHC-I vs. MHC-II Presentation Machinery Across Immune Lineages",
    subtitle = "Peripheral Blood vs. Periprosthetic Synovial Tissue"
  )

# 5. Export as a standalone figure
ggsave(
  "Figure_MHC_I_vs_II_Expression_Vertical.png",
  plot = p_mhc_vertical,
  width = 7.5,
  height = 10.5,
  dpi = 300,
  bg = "white"
)

ggsave(
  "Figure_MHC_I_vs_II_Expression_Vertical.svg",
  plot = p_mhc_vertical,
  width = 7.5,
  height = 10.5,
  device = "svg",
  bg = "white"
)

cat("Exported standalone vertical plot to 'Figure_MHC_I_vs_II_Expression_Vertical.png' and '.svg'\n")
# ===== End of file: temp4.R =====

# ===== Start of file: temp5.R =====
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

ggsave("Figure_Master_PMN_CCA_Overlays.png", plot = fig_overlays, width = 11.5, height = 11.0, dpi = 300, bg = "white")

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
ggsave("Figure_Master_GMDSC_Violin_Stats_Publication.png", 
       plot   = p_vln, 
       width  = 10.0, 
       height = 5.0, 
       dpi    = 300, 
       bg     = "white")

ggsave("Figure_Master_GMDSC_Violin_Stats_Publication.pdf", 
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

ggsave(
  "Figure_Master_Trajectory_Slingshot_Root0_Filtered.png",
  plot   = fig_trajectory_clean,
  width  = 13.5,
  height = 6.0,
  dpi    = 300,
  bg     = "white"
)

cat("Successfully exported Figure_Master_Trajectory_Slingshot_Root0_Filtered.png\n")
# ===== End of file: temp5.R =====

# ===== Start of file: temp6.R =====
# =============================================================================
# CELLCHAT PIPELINE: PMN SUBSETS -> T CELLS USING FINE_LABELS
# - Senders: C1: G-MDSC & C2: Mature PMN (from pmn_subset resolution 0.15)
# - Targets: CD4+ and CD8+ T cell subsets mapped directly from `fine_labels`
# - Microenvironment: Synovial Tissue (Compartment == "Tissue")
# =============================================================================

suppressPackageStartupMessages({
  library(CellChat)
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
  library(ComplexHeatmap)
})

# -----------------------------------------------------------------------------
# 1. INSPECT AND CONSOLIDATE T CELL SUBSETS FROM FINE_LABELS
# -----------------------------------------------------------------------------
cat("=== T-CELL SUBTYPES PRESENT IN FINE_LABELS ===\n")
t_subtypes <- pji_seurat@meta.data %>%
  filter(grepl("T[ _]?[Cc]ell|T[ _]?[Nn][Kk]|CD[48]", labels, ignore.case = TRUE) |
           grepl("CD4|CD8|Treg|Th1|Th2|Th17", fine_labels, ignore.case = TRUE)) %>%
  pull(fine_labels) %>%
  table()
print(t_subtypes)

# -----------------------------------------------------------------------------
# 2. ASSIGN FUNCTIONAL GROUPS FOR CELLCHAT
# -----------------------------------------------------------------------------
# Initialize with main labels
pji_seurat$CellChat_Group <- as.character(pji_seurat$labels)

# Map PMN Clusters from pmn_subset (res 0.15)
c1_barcodes <- colnames(pmn_subset)[pmn_subset$seurat_clusters == "1"]
c2_barcodes <- colnames(pmn_subset)[pmn_subset$seurat_clusters == "2"]
other_pmn   <- colnames(pmn_subset)[!pmn_subset$seurat_clusters %in% c("1", "2")]

pji_seurat$CellChat_Group[colnames(pji_seurat) %in% other_pmn]   <- "Other PMNs"
pji_seurat$CellChat_Group[colnames(pji_seurat) %in% c1_barcodes] <- "C1: G-MDSC"
pji_seurat$CellChat_Group[colnames(pji_seurat) %in% c2_barcodes] <- "C2: Mature PMN"

# Map CD4+ and CD8+ subsets using fine_labels
is_cd4 <- grepl("CD4|Treg|Helper|Th1|Th2|Th17", pji_seurat$fine_labels, ignore.case = TRUE)
is_cd8 <- grepl("CD8|Cytotoxic", pji_seurat$fine_labels, ignore.case = TRUE)

pji_seurat$CellChat_Group[is_cd4] <- "CD4+ T Cells"
pji_seurat$CellChat_Group[is_cd8] <- "CD8+ T Cells"

# -----------------------------------------------------------------------------
# 3. SUBSET SYNOVIAL TISSUE & VERIFY CELL COUNTS
# -----------------------------------------------------------------------------
target_cohort <- c("C1: G-MDSC", "C2: Mature PMN", "CD4+ T Cells", "CD8+ T Cells")

tissue_chat_seurat <- subset(
  pji_seurat,
  subset = Compartment == "Tissue" & CellChat_Group %in% target_cohort
)
tissue_chat_seurat$CellChat_Group <- factor(
  tissue_chat_seurat$CellChat_Group,
  levels = target_cohort
)

cat("\n=== SYNOVIAL TISSUE CELL COUNTS FOR CELLCHAT ===\n")
print(table(tissue_chat_seurat$CellChat_Group))

# Consolidate RNA assay layers
DefaultAssay(tissue_chat_seurat) <- "RNA"
if (inherits(tissue_chat_seurat[["RNA"]], "Assay5")) {
  tissue_chat_seurat[["RNA"]] <- JoinLayers(tissue_chat_seurat[["RNA"]])
}

# -----------------------------------------------------------------------------
# 4. COMPUTE COMMUNICATION PROBABILITIES (CORRECTED SYNTAX)
# -----------------------------------------------------------------------------
# In CellChat v2, 'type = "triMean"' belongs in computeCommunProb(),
# while 'min.cells' belongs strictly in filterCommunication()
cc_pji <- computeCommunProb(cc_pji, type = "triMean")

# Filter out low-abundance interactions (< 10 or 20 cells per group)
cc_pji <- filterCommunication(cc_pji, min.cells = 10)

# Compute pathway-level probabilities and aggregate network
cc_pji <- computeCommunProbPathway(cc_pji)
cc_pji <- aggregateNet(cc_pji)

# -----------------------------------------------------------------------------
# 5. EXTRACT DIRECTED PMN -> T CELL SIGNALING
# -----------------------------------------------------------------------------
senders_use   <- c("C1: G-MDSC", "C2: Mature PMN")
receivers_use <- c("CD4+ T Cells", "CD8+ T Cells")

# Extract communication interactions
df_crosstalk <- subsetCommunication(
  cc_pji,
  sources.use = senders_use,
  targets.use = receivers_use
) %>%
  arrange(desc(prob))

write.csv(df_crosstalk, "Table_CellChat_PMN_to_TCell_Full_Interactions.csv", row.names = FALSE)
cat(sprintf("\nSuccessfully extracted %d ligand-receptor interactions from PMNs to T cells.\n", nrow(df_crosstalk)))

# -----------------------------------------------------------------------------
# 6. FIGURE 1: DIRECTED BUBBLE PLOT ACROSS KEY PATHWAYS
# -----------------------------------------------------------------------------
priority_pathways <- intersect(
  c("OSM", "CXCL", "MIF", "GALECTIN", "TGFb", "ANNEXIN", "CEACAM", "ALCAM", "ADGRE5", "APP", "SPP1", "PECAM1"),
  cc_pji@netP$pathways
)

p_bubble <- netVisual_bubble(
  cc_pji,
  sources.use    = senders_use,
  targets.use    = receivers_use,
  signaling      = priority_pathways,
  remove.isolate = FALSE
) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, face = "bold", size = 9.5),
    axis.text.y     = element_text(face = "bold.italic", size = 8.5),
    plot.title      = element_text(face = "bold", hjust = 0.5, size = 13),
    panel.border    = element_rect(color = "#222222", fill = NA, linewidth = 0.85),
    legend.position = "right"
  ) +
  labs(
    title = "Synovial PMN-to-T Cell Signaling: C1 (G-MDSC) vs. C2 (Mature PMN)",
    x     = "Receptor-Ligand Interaction",
    y     = "Sender -> Receiver Pair"
  )

ggsave(
  "Figure_CellChat_PMN_to_TCell_Bubble.png",
  plot   = p_bubble,
  width  = 10.5,
  height = 7.5,
  dpi    = 300,
  bg     = "white"
)

# -----------------------------------------------------------------------------
# 7. FIGURE 2: OUTGOING INFORMATION FLOW COMPARISON (C1 vs. C2)
# -----------------------------------------------------------------------------
c1_flow <- df_crosstalk %>%
  filter(source == "C1: G-MDSC") %>%
  group_by(pathway_name) %>%
  summarise(Strength_C1 = sum(prob), .groups = "drop")

c2_flow <- df_crosstalk %>%
  filter(source == "C2: Mature PMN") %>%
  group_by(pathway_name) %>%
  summarise(Strength_C2 = sum(prob), .groups = "drop")

flow_comparison <- full_join(c1_flow, c2_flow, by = "pathway_name") %>%
  replace_na(list(Strength_C1 = 0, Strength_C2 = 0)) %>%
  mutate(Total_Strength = Strength_C1 + Strength_C2) %>%
  arrange(desc(Total_Strength)) %>%
  slice_head(n = 10) %>%
  tidyr::pivot_longer(
    cols      = c(Strength_C1, Strength_C2),
    names_to  = "Sender",
    values_to = "Signaling_Strength"
  ) %>%
  mutate(
    Sender = ifelse(Sender == "Strength_C1", "C1: G-MDSC", "C2: Mature PMN")
  )

p_flow <- ggplot(flow_comparison, aes(x = reorder(pathway_name, Signaling_Strength), y = Signaling_Strength, fill = Sender)) +
  geom_bar(stat = "identity", position = "dodge", color = "#222222", linewidth = 0.5, width = 0.75) +
  scale_fill_manual(values = c("C1: G-MDSC" = "#800026", "C2: Mature PMN" = "#2166AC")) +
  coord_flip() +
  theme_classic(base_size = 12) +
  theme(
    axis.title.x     = element_text(face = "bold", size = 11.5, margin = margin(t = 6)),
    axis.title.y     = element_blank(),
    axis.text        = element_text(face = "bold", color = "#111111", size = 10),
    plot.title       = element_text(face = "bold", size = 13, hjust = 0),
    plot.subtitle    = element_text(size = 10.5, color = "grey30", margin = margin(b = 6)),
    panel.border     = element_rect(color = "#222222", fill = NA, linewidth = 0.85),
    legend.position  = "top",
    legend.title     = element_blank(),
    legend.text      = element_text(face = "bold", size = 10.5)
  ) +
  labs(
    title    = "Outgoing Pathway Information Flow to Synovial T Cells",
    subtitle = "Comparing communication intensity from C1 (G-MDSC) vs. C2 (Mature PMN)",
    y        = "Aggregated Communication Probability"
  )

ggsave(
  "Figure_CellChat_PMN_to_TCell_Pathway_Flow.png",
  plot   = p_flow,
  width  = 7.5,
  height = 5.5,
  dpi    = 300,
  bg     = "white"
)

# -----------------------------------------------------------------------------
# 8. FIGURE 3: PATHWAY-LEVEL CHORD DIAGRAMS FOR TOP DIVERGENT PATHWAYS
# -----------------------------------------------------------------------------
top_divergent <- flow_comparison %>%
  group_by(pathway_name) %>%
  summarise(Delta = abs(Signaling_Strength[Sender == "C1: G-MDSC"] - Signaling_Strength[Sender == "C2: Mature PMN"])) %>%
  arrange(desc(Delta)) %>%
  slice_head(n = 2) %>%
  pull(pathway_name)

cat(sprintf("\nTop divergent signaling pathways: %s and %s\n", top_divergent[1], top_divergent[2]))

pdf("Figure_CellChat_Top_Divergent_Chord_Diagrams.pdf", width = 8.0, height = 8.0)
par(mfrow = c(1, 2))
for (pw in top_divergent) {
  netVisual_chord_gene(
    cc_pji,
    sources.use = senders_use,
    targets.use = receivers_use,
    signaling   = pw,
    title.name  = paste0(pw, " Signaling Pathway"),
    legend.pos.x = 10
  )
}
dev.off()

cat("\n=======================================================\n")
cat("CELLCHAT PIPELINE COMPLETE. GENERATED DELIVERABLES:\n")
cat(" - Table_CellChat_PMN_to_TCell_Full_Interactions.csv\n")
cat(" - Figure_CellChat_PMN_to_TCell_Bubble.png\n")
cat(" - Figure_CellChat_PMN_to_TCell_Pathway_Flow.png\n")
cat(" - Figure_CellChat_Top_Divergent_Chord_Diagrams.pdf\n")
cat("=======================================================\n")
# ===== End of file: temp6.R =====

# ===== Start of file: temp7.R =====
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

# ===== End of file: temp7.R =====

# ===== Start of file: temp8.R =====
# =============================================================================
# MASTER CELLCHAT PIPELINE: C1 G-MDSC vs. C2 MATURE PMN -> SYNOVIAL T CELLS
# - Evaluates outgoing signaling from C1 (G-MDSC) and C2 (Mature PMN)
# - Targets: Synovial CD4+ T Cells and CD8+ T Cells
# - Produces: Diagnostic Bubble Plot, Outgoing Information Flow, and Chord Diagrams
# =============================================================================

suppressPackageStartupMessages({
  library(CellChat)
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(ComplexHeatmap)
})

# -----------------------------------------------------------------------------
# 1. MAP DISCRETE PMN & T CELL COHORTS IN GLOBAL SEURAT OBJECT
# -----------------------------------------------------------------------------
# Base identity mapping
pji_seurat$CellChat_Functional_Group <- as.character(pji_seurat$labels)

# Extract specific PMN cluster barcode assignments from pmn_subset (res 0.15)
c1_barcodes <- colnames(pmn_subset)[pmn_subset$seurat_clusters == "1"]
c2_barcodes <- colnames(pmn_subset)[pmn_subset$seurat_clusters == "2"]

pji_seurat$CellChat_Functional_Group[pji_seurat$labels == "Neutrophils"] <- "Other PMNs"
pji_seurat$CellChat_Functional_Group[c1_barcodes] <- "C1: G-MDSC"
pji_seurat$CellChat_Functional_Group[c2_barcodes] <- "C2: Mature PMN"

# Map consolidated CD4+ and CD8+ T cells
t_cell_mask <- !is.na(pji_seurat$T_lineage_consolidated) & pji_seurat$T_lineage_consolidated != "Other"
pji_seurat$CellChat_Functional_Group[t_cell_mask] <- pji_seurat$T_lineage_consolidated[t_cell_mask]

# -----------------------------------------------------------------------------
# 2. SUBSET SYNOVIAL TISSUE MICROENVIRONMENT
# -----------------------------------------------------------------------------
cohort_groups <- c("C1: G-MDSC", "C2: Mature PMN", "CD4+ T Cells", "CD8+ T Cells")

tissue_chat_seurat <- subset(
  pji_seurat,
  subset = Compartment == "Tissue" & CellChat_Functional_Group %in% cohort_groups
)
tissue_chat_seurat$CellChat_Functional_Group <- factor(
  tissue_chat_seurat$CellChat_Functional_Group,
  levels = cohort_groups
)

cat("\n=== SYNOVIAL TISSUE CELL COUNTS FOR CELLCHAT ===\n")
print(table(tissue_chat_seurat$CellChat_Functional_Group))

# Ensure layers are consolidated in RNA assay
DefaultAssay(tissue_chat_seurat) <- "RNA"
if (inherits(tissue_chat_seurat[["RNA"]], "Assay5")) {
  tissue_chat_seurat[["RNA"]] <- JoinLayers(tissue_chat_seurat[["RNA"]])
}

# -----------------------------------------------------------------------------
# 3. BUILD CELLCHAT OBJECT & INFER INTERCELLULAR NETWORK
# -----------------------------------------------------------------------------
cc_pji <- createCellChat(
  object   = tissue_chat_seurat,
  group.by = "CellChat_Functional_Group",
  assay    = "RNA"
)

# Use full human ligand-receptor database
cc_pji@DB <- CellChatDB.human

# Preprocess expression data
cc_pji <- subsetData(cc_pji)
cc_pji <- identifyOverExpressedGenes(cc_pji)
cc_pji <- identifyOverExpressedInteractions(cc_pji)

# Compute communication probabilities using triMean (robust to single-cell dropouts)
cc_pji <- computeCommunProb(cc_pji, type = "triMean", min.cells = 20)
cc_pji <- filterCommunication(cc_pji, min.cells = 20)
cc_pji <- computeCommunProbPathway(cc_pji)
cc_pji <- aggregateNet(cc_pji)

# -----------------------------------------------------------------------------
# 4. EXTRACT DIRECTED PMN -> T CELL SIGNALING
# -----------------------------------------------------------------------------
senders_use   <- c("C1: G-MDSC", "C2: Mature PMN")
receivers_use <- c("CD4+ T Cells", "CD8+ T Cells")

# Extract communication interactions
df_crosstalk <- subsetCommunication(
  cc_pji,
  sources.use = senders_use,
  targets.use = receivers_use
) %>%
  arrange(desc(prob))

write.csv(df_crosstalk, "Table_CellChat_PMN_to_TCell_Full_Interactions.csv", row.names = FALSE)
cat(sprintf("\nExtracted %d ligand-receptor interactions from PMNs to T cells.\n", nrow(df_crosstalk)))

# -----------------------------------------------------------------------------
# 5. FIGURE 1: TARGETED BUBBLE PLOT (KEY SUPPRESSIVE & INFLAMMATORY PATHWAYS)
# -----------------------------------------------------------------------------
# Focus on identified biological axes: OSM, Chemokines, Galectin, Annexin, Checkpoints, Alarmins
priority_pathways <- intersect(
  c("OSM", "CXCL", "MIF", "GALECTIN", "TGFb", "ANNEXIN", "CEACAM", "ALCAM", "ADGRE5", "APP", "SPP1", "PECAM1"),
  cc_pji@netP$pathways
)

p_bubble <- netVisual_bubble(
  cc_pji,
  sources.use    = senders_use,
  targets.use    = receivers_use,
  signaling      = priority_pathways,
  remove.isolate = FALSE
) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, face = "bold", size = 9.5),
    axis.text.y     = element_text(face = "bold.italic", size = 8.5),
    plot.title      = element_text(face = "bold", hjust = 0.5, size = 13),
    panel.border    = element_rect(color = "#222222", fill = NA, linewidth = 0.85),
    legend.position = "right"
  ) +
  labs(
    title = "Synovial PMN-to-T Cell Signaling: C1 (G-MDSC) vs. C2 (Mature PMN)",
    x     = "Receptor-Ligand Interaction",
    y     = "Sender -> Receiver Pair"
  )

ggsave(
  "Figure_CellChat_PMN_to_TCell_Bubble.png",
  plot   = p_bubble,
  width  = 10.5,
  height = 7.5,
  dpi    = 300,
  bg     = "white"
)

# -----------------------------------------------------------------------------
# 6. FIGURE 2: OUTGOING INFORMATION FLOW COMPARISON (C1 vs. C2)
# -----------------------------------------------------------------------------
c1_flow <- df_crosstalk %>%
  filter(source == "C1: G-MDSC") %>%
  group_by(pathway_name) %>%
  summarise(Strength_C1 = sum(prob), .groups = "drop")

c2_flow <- df_crosstalk %>%
  filter(source == "C2: Mature PMN") %>%
  group_by(pathway_name) %>%
  summarise(Strength_C2 = sum(prob), .groups = "drop")

flow_comparison <- full_join(c1_flow, c2_flow, by = "pathway_name") %>%
  replace_na(list(Strength_C1 = 0, Strength_C2 = 0)) %>%
  mutate(Total_Strength = Strength_C1 + Strength_C2) %>%
  arrange(desc(Total_Strength)) %>%
  slice_head(n = 10) %>%
  tidyr::pivot_longer(
    cols      = c(Strength_C1, Strength_C2),
    names_to  = "Sender",
    values_to = "Signaling_Strength"
  ) %>%
  mutate(
    Sender = ifelse(Sender == "Strength_C1", "C1: G-MDSC", "C2: Mature PMN")
  )

p_flow <- ggplot(flow_comparison, aes(x = reorder(pathway_name, Signaling_Strength), y = Signaling_Strength, fill = Sender)) +
  geom_bar(stat = "identity", position = "dodge", color = "#222222", linewidth = 0.5, width = 0.75) +
  scale_fill_manual(values = c("C1: G-MDSC" = "#800026", "C2: Mature PMN" = "#2166AC")) +
  coord_flip() +
  theme_classic(base_size = 12) +
  theme(
    axis.title.x     = element_text(face = "bold", size = 11.5, margin = margin(t = 6)),
    axis.title.y     = element_blank(),
    axis.text        = element_text(face = "bold", color = "#111111", size = 10),
    plot.title       = element_text(face = "bold", size = 13, hjust = 0),
    plot.subtitle    = element_text(size = 10.5, color = "grey30", margin = margin(b = 6)),
    panel.border     = element_rect(color = "#222222", fill = NA, linewidth = 0.85),
    legend.position  = "top",
    legend.title     = element_blank(),
    legend.text      = element_text(face = "bold", size = 10.5)
  ) +
  labs(
    title    = "Outgoing Pathway Information Flow to Synovial T Cells",
    subtitle = "Comparing communication intensity from C1 (G-MDSC) vs. C2 (Mature PMN)",
    y        = "Aggregated Communication Probability"
  )

ggsave(
  "Figure_CellChat_PMN_to_TCell_Pathway_Flow.png",
  plot   = p_flow,
  width  = 7.5,
  height = 5.5,
  dpi    = 300,
  bg     = "white"
)

# -----------------------------------------------------------------------------
# 7. FIGURE 3: PATHWAY-LEVEL CHORD DIAGRAMS FOR TOP DIVERGENT PATHWAYS
# -----------------------------------------------------------------------------
# Identify the top 2 pathways displaying the strongest differential in C1 vs C2
top_divergent <- flow_comparison %>%
  group_by(pathway_name) %>%
  summarise(Delta = abs(Signaling_Strength[Sender == "C1: G-MDSC"] - Signaling_Strength[Sender == "C2: Mature PMN"])) %>%
  arrange(desc(Delta)) %>%
  slice_head(n = 2) %>%
  pull(pathway_name)

cat(sprintf("\nTop divergent signaling pathways identified: %s and %s\n", top_divergent[1], top_divergent[2]))

pdf("Figure_CellChat_Top_Divergent_Chord_Diagrams.pdf", width = 8.0, height = 8.0)
par(mfrow = c(1, 2))
for (pw in top_divergent) {
  netVisual_chord_gene(
    cc_pji,
    sources.use = senders_use,
    targets.use = receivers_use,
    signaling   = pw,
    title.name  = paste0(pw, " Signaling Pathway"),
    legend.pos.x = 10
  )
}
dev.off()

cat("\n=======================================================\n")
cat("CELLCHAT PIPELINE COMPLETE. GENERATED DELIVERABLES:\n")
cat(" - Table_CellChat_PMN_to_TCell_Full_Interactions.csv\n")
cat(" - Figure_CellChat_PMN_to_TCell_Bubble.png\n")
cat(" - Figure_CellChat_PMN_to_TCell_Pathway_Flow.png\n")
cat(" - Figure_CellChat_Top_Divergent_Chord_Diagrams.pdf\n")
cat("=======================================================\n")
# ===== End of file: temp8.R =====

# ===== Start of file: tempcdexpansion.R =====
# =============================================================================
# SINGLE-CELL COMMUNICATION PIPELINE (CELLCHAT v2) - PJI BLOOD VS TISSUE
# POPULATION-SIZE-WEIGHTED, EQUALIZED, QC-FILTERED COMPARATIVE PIPELINE
# =============================================================================
library(Seurat)
library(CellChat)
library(Matrix)
library(patchwork)
library(dplyr)
library(ggplot2)
library(igraph)
library(ComplexHeatmap)
library(circlize)
library(cowplot)
library(ggrepel)

if (!requireNamespace("ggh4x", quietly = TRUE)) install.packages("ggh4x")
library(ggh4x)

options(stringsAsFactors = FALSE)
set.seed(42)

# -----------------------------------------------------------------------------
# HELPER FUNCTIONS & SETUP
# -----------------------------------------------------------------------------
label_map <- c(
  "Monocyte"    = "Monocytes",
  "Neutrophils" = "Neutrophils",
  "NK_cell"     = "NK Cells",
  "T_cells"     = "T Cells"
)

lineage_levels <- c("Neutrophils", "Monocytes", "NK Cells", "T Cells")

lineage_cols <- c(
  "Neutrophils" = "#D95F02", 
  "Monocytes"   = "#1B9E77", 
  "NK Cells"    = "#7570B3", 
  "T Cells"     = "#E7298A"
)
comp_cols <- c("Blood" = "#2166AC", "Tissue" = "#B2182B")

# Ingestion function enforcing QC: UMI floor, gene floor, mito cap, and gene pruning
load_sample_qc <- function(h5_path, csv_path, sample_name, 
                           min_genes = 200, 
                           min_umis  = 500, 
                           max_mito  = 20) {
  
  counts <- Read10X_h5(h5_path)
  if (is.list(counts)) {
    counts <- if ("Gene Expression" %in% names(counts)) counts[["Gene Expression"]] else counts[[1]]
  }
  
  meta <- read.csv(csv_path, row.names = 1, check.names = FALSE)
  
  # 1. Barcode intersection
  common_cells <- intersect(colnames(counts), rownames(meta))
  counts <- counts[, common_cells]
  meta   <- meta[common_cells, , drop = FALSE]
  
  # 2. Lineage mapping & pruning to explicit 4 targets
  meta$raw_label <- as.character(meta$pruned.labels)
  valid_cells    <- rownames(meta)[meta$raw_label %in% names(label_map)]
  counts         <- counts[, valid_cells]
  meta           <- meta[valid_cells, , drop = FALSE]
  
  # 3. Cell-level QC metrics
  nFeature <- Matrix::colSums(counts > 0)
  nCount   <- Matrix::colSums(counts)
  
  mito_genes <- grep("^MT-", rownames(counts), value = TRUE, ignore.case = TRUE)
  percent_mito <- if (length(mito_genes) > 0) {
    (Matrix::colSums(counts[mito_genes, , drop = FALSE]) / nCount) * 100
  } else {
    rep(0, ncol(counts))
  }
  
  # 4. Filter damaged/empty cells
  pass_qc <- which(nFeature >= min_genes & nCount >= min_umis & percent_mito <= max_mito)
  
  dropped_cells <- ncol(counts) - length(pass_qc)
  cat(sprintf("[%s] Ingested: %d | Dropped by QC: %d | Retained: %d\n", 
              sample_name, ncol(counts), dropped_cells, length(pass_qc)))
  
  counts <- counts[, pass_qc]
  meta   <- meta[pass_qc, , drop = FALSE]
  
  # 5. Gene-level pruning (drop unexpressed genes)
  genes_pass <- Matrix::rowSums(counts > 0) >= 3
  counts     <- counts[genes_pass, ]
  
  meta$labels    <- factor(label_map[meta$raw_label], levels = lineage_levels)
  meta$raw_label <- NULL
  
  meta$Sample_name <- sample_name
  colnames(counts) <- paste0(sample_name, "_", colnames(counts))
  rownames(meta)   <- paste0(sample_name, "_", rownames(meta))
  
  return(list(counts = counts, meta = meta))
}

normalize_for_cellchat <- function(counts_mat) {
  NormalizeData(counts_mat, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
}

base_dir <- "I:/Zach's Lab Stuff (Migrated)/Experuments (Migrated)/X031 PJICranio scRNA-seq/Cell Annotation/"

# -----------------------------------------------------------------------------
# 1. LOAD, QC-FILTER, AND INGEST SAMPLES (PAIRED DONORS: PT 2 & PT 3)
# -----------------------------------------------------------------------------
b2 <- load_sample_qc(paste0(base_dir, "PJI 2 Blood.h5"),  paste0(base_dir, "PJI2B_main.csv"), "Pt_2")
b5 <- load_sample_qc(paste0(base_dir, "PJI 5 Blood.h5"),  paste0(base_dir, "PJI5B_main.csv"), "Pt_3")
t2 <- load_sample_qc(paste0(base_dir, "PJI 2 Tissue.h5"), paste0(base_dir, "PJI2T_main.csv"), "Pt_2")
t5 <- load_sample_qc(paste0(base_dir, "PJI 5 Tissue.h5"), paste0(base_dir, "PJI5T_main.csv"), "Pt_3")

# -----------------------------------------------------------------------------
# 1B. UMI EQUALIZATION
# -----------------------------------------------------------------------------
target_umi_cap <- 3000

b2$counts <- SampleUMI(b2$counts, max.umi = target_umi_cap, upsample = FALSE)
b5$counts <- SampleUMI(b5$counts, max.umi = target_umi_cap, upsample = FALSE)
t2$counts <- SampleUMI(t2$counts, max.umi = target_umi_cap, upsample = FALSE)
t5$counts <- SampleUMI(t5$counts, max.umi = target_umi_cap, upsample = FALSE)

cat("\n--- POST-DOWNSAMPLING MEDIAN UMIs ---\n")
cat("Pt 2 Blood :", median(colSums(b2$counts)), "\n")
cat("Pt 3 Blood :", median(colSums(b5$counts)), "\n")
cat("Pt 2 Tissue:", median(colSums(t2$counts)), "\n")
cat("Pt 3 Tissue:", median(colSums(t5$counts)), "\n\n")

options(future.globals.maxSize = 4000 * 1024^2) 
future::plan("multisession", workers = 2) 

combine_counts_union <- function(mat1, mat2) {
  all_genes <- union(rownames(mat1), rownames(mat2))
  m1_expanded <- Matrix::Matrix(0, nrow = length(all_genes), ncol = ncol(mat1), 
                                dimnames = list(all_genes, colnames(mat1)), sparse = TRUE)
  m1_expanded[rownames(mat1), ] <- mat1
  
  m2_expanded <- Matrix::Matrix(0, nrow = length(all_genes), ncol = ncol(mat2), 
                                dimnames = list(all_genes, colnames(mat2)), sparse = TRUE)
  m2_expanded[rownames(mat2), ] <- mat2
  
  cbind(m1_expanded, m2_expanded)
}

# -----------------------------------------------------------------------------
# 2. POOLED PAIRED BLOOD ANALYSIS (POPULATION.SIZE = TRUE)
# -----------------------------------------------------------------------------
counts_blood <- combine_counts_union(b2$counts, b5$counts)
meta_blood   <- rbind(b2$meta, b5$meta)
meta_blood$labels <- droplevels(meta_blood$labels)
norm_blood   <- normalize_for_cellchat(counts_blood)

cellchat.blood <- createCellChat(object = norm_blood, meta = meta_blood, group.by = "labels")
cellchat.blood@DB <- subsetDB(CellChatDB.human)
cellchat.blood <- subsetData(cellchat.blood)
cellchat.blood@idents <- droplevels(cellchat.blood@idents)

cellchat.blood <- identifyOverExpressedGenes(cellchat.blood, do.fast = TRUE)
cellchat.blood <- identifyOverExpressedInteractions(cellchat.blood)

# ACTIVATED: population.size = TRUE
cellchat.blood <- computeCommunProb(
  cellchat.blood, 
  type = "triMean", 
  raw.use = TRUE, 
  population.size = TRUE, 
  seed.use = 42
)
cellchat.blood <- filterCommunication(cellchat.blood, min.cells = 10)
cellchat.blood <- computeCommunProbPathway(cellchat.blood)
cellchat.blood <- aggregateNet(cellchat.blood)
cellchat.blood <- netAnalysis_computeCentrality(cellchat.blood, slot.name = "netP")

saveRDS(cellchat.blood, file = "PJI_Blood_CellChat_v2_PopSize.rds")

# -----------------------------------------------------------------------------
# 3. POOLED PAIRED TISSUE ANALYSIS (POPULATION.SIZE = TRUE)
# -----------------------------------------------------------------------------
counts_tissue <- combine_counts_union(t2$counts, t5$counts)
meta_tissue   <- rbind(t2$meta, t5$meta)
meta_tissue$labels <- droplevels(meta_tissue$labels)
norm_tissue   <- normalize_for_cellchat(counts_tissue)

cellchat.tissue <- createCellChat(object = norm_tissue, meta = meta_tissue, group.by = "labels")
cellchat.tissue@DB <- subsetDB(CellChatDB.human)
cellchat.tissue <- subsetData(cellchat.tissue)
cellchat.tissue@idents <- droplevels(cellchat.tissue@idents)

cellchat.tissue <- identifyOverExpressedGenes(cellchat.tissue, do.fast = TRUE)
cellchat.tissue <- identifyOverExpressedInteractions(cellchat.tissue)

# ACTIVATED: population.size = TRUE
cellchat.tissue <- computeCommunProb(
  cellchat.tissue, 
  type = "triMean", 
  raw.use = TRUE, 
  population.size = TRUE, 
  seed.use = 42
)
cellchat.tissue <- filterCommunication(cellchat.tissue, min.cells = 10)
cellchat.tissue <- computeCommunProbPathway(cellchat.tissue)
cellchat.tissue <- aggregateNet(cellchat.tissue)
cellchat.tissue <- netAnalysis_computeCentrality(cellchat.tissue, slot.name = "netP")

saveRDS(cellchat.tissue, file = "PJI_Tissue_CellChat_v2_PopSize.rds")

# -----------------------------------------------------------------------------
# 4. MERGED MASTER OBJECT (BLOOD VS TISSUE)
# -----------------------------------------------------------------------------
shared_lineage <- intersect(lineage_levels, union(levels(cellchat.blood@idents), levels(cellchat.tissue@idents)))
cellchat.blood@idents  <- factor(cellchat.blood@idents, levels = shared_lineage)
cellchat.tissue@idents <- factor(cellchat.tissue@idents, levels = shared_lineage)

object.list <- list(Blood = cellchat.blood, Tissue = cellchat.tissue)
cellchat.merged <- mergeCellChat(object.list, add.names = names(object.list), cell.prefix = TRUE)

saveRDS(cellchat.merged, file = "PJI_Merged_CellChat_v2_PopSize.rds")

# -----------------------------------------------------------------------------
# 5. REVIEWER 2 SENSITIVITY ANALYSIS (POPULATION.SIZE = TRUE)
# -----------------------------------------------------------------------------
# Pt 2 Tissue
norm_t2 <- normalize_for_cellchat(t2$counts)
cellchat.pt2 <- createCellChat(object = norm_t2, meta = t2$meta, group.by = "labels")
cellchat.pt2@DB <- subsetDB(CellChatDB.human)
cellchat.pt2 <- subsetData(cellchat.pt2) 
cellchat.pt2@idents <- droplevels(cellchat.pt2@idents)
cellchat.pt2 <- identifyOverExpressedGenes(cellchat.pt2, do.fast = TRUE)
cellchat.pt2 <- identifyOverExpressedInteractions(cellchat.pt2)
cellchat.pt2 <- computeCommunProb(cellchat.pt2, type = "triMean", raw.use = TRUE, population.size = TRUE, seed.use = 42)
cellchat.pt2 <- filterCommunication(cellchat.pt2, min.cells = 10)
cellchat.pt2 <- computeCommunProbPathway(cellchat.pt2)
cellchat.pt2 <- aggregateNet(cellchat.pt2)
cellchat.pt2 <- netAnalysis_computeCentrality(cellchat.pt2, slot.name = "netP")
saveRDS(cellchat.pt2, file = "PJI_Pt2_Tissue_PopSize.rds")

# Pt 3 Tissue (Standard Filtering: min.cells = 10)
norm_t5 <- normalize_for_cellchat(t5$counts)
cellchat.pt5 <- createCellChat(object = norm_t5, meta = t5$meta, group.by = "labels")
cellchat.pt5@DB <- subsetDB(CellChatDB.human)
cellchat.pt5 <- subsetData(cellchat.pt5) 
cellchat.pt5@idents <- droplevels(cellchat.pt5@idents)
cellchat.pt5 <- identifyOverExpressedGenes(cellchat.pt5, do.fast = TRUE)
cellchat.pt5 <- identifyOverExpressedInteractions(cellchat.pt5)
cellchat.pt5 <- computeCommunProb(cellchat.pt5, type = "triMean", raw.use = TRUE, population.size = TRUE, seed.use = 42)
cellchat.pt5 <- filterCommunication(cellchat.pt5, min.cells = 10)
cellchat.pt5 <- computeCommunProbPathway(cellchat.pt5)
cellchat.pt5 <- aggregateNet(cellchat.pt5)
cellchat.pt5 <- netAnalysis_computeCentrality(cellchat.pt5, slot.name = "netP")
saveRDS(cellchat.pt5, file = "PJI_Pt3_Tissue_PopSize.rds")

# Pt 3 Tissue (UNFILTERED: min.cells = 0)
cellchat.pt5_unfiltered <- createCellChat(object = norm_t5, meta = t5$meta, group.by = "labels")
cellchat.pt5_unfiltered@DB <- subsetDB(CellChatDB.human)
cellchat.pt5_unfiltered <- subsetData(cellchat.pt5_unfiltered) 
cellchat.pt5_unfiltered@idents <- droplevels(cellchat.pt5_unfiltered@idents)
cellchat.pt5_unfiltered <- identifyOverExpressedGenes(cellchat.pt5_unfiltered, do.fast = TRUE)
cellchat.pt5_unfiltered <- identifyOverExpressedInteractions(cellchat.pt5_unfiltered)
cellchat.pt5_unfiltered <- computeCommunProb(cellchat.pt5_unfiltered, type = "triMean", raw.use = TRUE, population.size = TRUE, seed.use = 42)
cellchat.pt5_unfiltered <- filterCommunication(cellchat.pt5_unfiltered, min.cells = 0)
cellchat.pt5_unfiltered <- computeCommunProbPathway(cellchat.pt5_unfiltered)

future::plan("sequential")

# Conserved pathway evaluation
pt2_pathways            <- cellchat.pt2@netP$pathways
pt5_pathways            <- cellchat.pt5@netP$pathways
pt5_unfiltered_pathways <- cellchat.pt5_unfiltered@netP$pathways

conserved_standard   <- intersect(pt2_pathways, pt5_pathways)
conserved_unfiltered <- intersect(pt2_pathways, pt5_unfiltered_pathways)
rescued_pathways     <- setdiff(conserved_unfiltered, conserved_standard)

cat("\n======================================================\n")
cat("DONOR-LEVEL SENSITIVITY (WITH POPULATION SIZE)\n")
cat("======================================================\n")
cat("Conserved Pathways (min.cells = 10):\n")
print(conserved_standard)
cat("\nRescued Pathways (unfiltered):\n")
print(rescued_pathways)
cat("======================================================\n\n")

# -----------------------------------------------------------------------------
# 6. FIGURES & VISUALIZATIONS
# -----------------------------------------------------------------------------

# --- PANEL A: INTERACTION COUNTS & WEIGHTS ---
p_num <- compareInteractions(cellchat.merged, show.legend = FALSE, group = c(1, 2), measure = "count")
p_wt  <- compareInteractions(cellchat.merged, show.legend = FALSE, group = c(1, 2), measure = "weight")

bar_theme <- theme_classic(base_size = 11) +
  theme(
    axis.line = element_line(color = "#222222", linewidth = 0.6),
    axis.ticks = element_line(color = "#222222", linewidth = 0.5),
    axis.text.x = element_text(color = "#222222", face = "bold", size = 12),
    axis.text.y = element_text(color = "#222222", face = "bold", size = 12),
    axis.title.x = element_blank(),
    axis.title.y = element_text(color = "#222222", face = "bold", size = 11, margin = margin(r = 6)),
    plot.title = element_blank(),
    legend.position = "none",
    panel.grid.major.y = element_line(color = "#EBEBEB", linewidth = 0.4),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(t = 12, r = 10, b = 6, l = 8)
  )

recolor_cellchat_bar <- function(p, y_label) {
  p$layers[[1]]$mapping <- aes(fill = dataset)
  p_styled <- p + 
    scale_fill_manual(values = comp_cols, guide = "none") +
    bar_theme +
    labs(y = y_label)
  
  text_layer_idx <- which(sapply(p_styled$layers, function(l) inherits(l$geom, "GeomText")))
  if (length(text_layer_idx) > 0) {
    p_styled$layers[[text_layer_idx]]$aes_params$fontface <- "bold"
    p_styled$layers[[text_layer_idx]]$aes_params$colour   <- "#222222"
    p_styled$layers[[text_layer_idx]]$aes_params$size     <- 3.8
  }
  return(p_styled)
}

p_global_polished <- cowplot::plot_grid(
  recolor_cellchat_bar(p_num, "Number of Inferred Interactions"), 
  recolor_cellchat_bar(p_wt, "Interaction Strength"), 
  nrow = 1, align = "h", axis = "tb"
)

ggsave("Figure_Global_Interactions_Count_Weight_Polished.png", plot = p_global_polished, width = 5.2, height = 3.6, dpi = 300, bg = "white")


# --- PANEL B: DIFFERENTIAL HEATMAP ---
diff_mat <- cellchat.merged@net$Tissue$weight - cellchat.merged@net$Blood$weight
diff_mat <- diff_mat[lineage_levels, lineage_levels]

max_abs <- max(abs(diff_mat), na.rm = TRUE)
col_fun <- colorRamp2(c(-max_abs, 0, max_abs), c("#2166AC", "#F7F7F7", "#B2182B"))

ht_diff <- Heatmap(
  diff_mat,
  name = "Interaction\nStrength:\nTissue \nvs. Blood",
  col = col_fun,
  rect_gp = gpar(col = "white", lwd = 2.5),
  width = unit(7.0, "cm"),
  height = unit(7.0, "cm"),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_names_side = "left",
  column_names_side = "top",
  column_names_rot = 0,
  column_names_centered = TRUE,
  row_title = "Source (Sender)",
  column_title = "Target (Receiver)",
  row_title_gp = gpar(fontsize = 8.5, fontface = "bold"),
  column_title_gp = gpar(fontsize = 8.5, fontface = "bold"),
  row_names_gp = gpar(fontsize = 8.5, fontface = "bold"),
  column_names_gp = gpar(fontsize = 8.5, fontface = "bold"),
  heatmap_legend_param = list(
    title_gp = gpar(fontsize = 10, fontface = "bold"),
    labels_gp = gpar(fontsize = 8.5),
    legend_height = unit(4, "cm")
  )
)

png("Figure_3_Differential_Heatmap_Clean_FullNames.png", width = 5.8, height = 4.8, units = "in", res = 300)
draw(ht_diff, padding = unit(c(3, 3, 3, 3), "mm"))
dev.off()


# --- PANEL C: RANKNET ---
p_ranknet <- rankNet(
  cellchat.merged, 
  mode = "comparison", 
  measure = "weight",
  color.use = c(comp_cols["Blood"], comp_cols["Tissue"]),
  stacked = TRUE, 
  do.stat = TRUE
)

p_ranknet_pretty <- p_ranknet + 
  theme_classic(base_size = 11) +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid.major.x = element_line(color = "#E5E5E5", linewidth = 0.4),
    axis.text.y = element_text(face = "bold", color = "#222222", size = 10),
    axis.text.x = element_text(color = "#333333"),
    axis.title = element_text(face = "bold", size = 11),
    plot.title = element_text(face = "bold", size = 13, hjust = 0, margin = margin(b = 8)),
    legend.position = "top",
    legend.justification = "right",
    legend.title = element_blank(),
    legend.text = element_text(size = 10),
    plot.margin = margin(t = 12, r = 18, b = 12, l = 10)
  ) +
  labs(title = "Top Signaling Pathways", x = "Signaling Pathway", y = "Relative Information Flow")

ggsave("Figure_4_Top_Signaling_Pathways_RankNet.png", plot = p_ranknet_pretty, width = 6.5, height = 8.5, dpi = 300, bg = "white")


# --- PANEL D: SIGNALING ROLE VECTORS ---
p.blood  <- netAnalysis_signalingRole_scatter(cellchat.blood)
p.tissue <- netAnalysis_signalingRole_scatter(cellchat.tissue)

df.blood  <- p.blood$data %>% mutate(Group = "Blood")
df.tissue <- p.tissue$data %>% mutate(Group = "Tissue")
plot_data <- bind_rows(df.blood, df.tissue)

plot_arrows <- inner_join(
  df.blood %>% dplyr::select(labels, x, y), 
  df.tissue %>% dplyr::select(labels, xend = x, yend = y), 
  by = "labels"
)

p_vector_roles_vertical <- ggplot(plot_data, aes(x = x, y = y, color = Group)) +
  geom_point(aes(shape = Group, fill = Group), size = 3.5, stroke = 0.7, color = "black") +
  geom_segment(
    data = plot_arrows, 
    aes(x = x, y = y, xend = xend, yend = yend), 
    arrow = arrow(length = unit(0.20, "cm"), type = "closed"), 
    color = "#222222", linewidth = 0.75, inherit.aes = FALSE
  ) +
  facet_wrap(~labels, nrow = 4, ncol = 1, scales = "fixed") + 
  scale_fill_manual(values = comp_cols) +
  scale_color_manual(values = comp_cols) +
  scale_shape_manual(values = c("Blood" = 21, "Tissue" = 24)) +
  theme_classic(base_size = 11) +
  theme(
    aspect.ratio = 0.80,
    panel.grid.major = element_line(color = "#EBEBEB", linewidth = 0.4),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "#222222", fill = NA, linewidth = 0.8),
    panel.spacing.y = unit(2.0, "mm"),
    axis.line = element_blank(),
    axis.text = element_text(color = "#222222", face = "bold", size = 10.5),
    axis.title.x = element_text(face = "bold", size = 11.5, margin = margin(t = 5)),
    axis.title.y = element_text(face = "bold", size = 11.5, margin = margin(r = 5)),
    strip.background = element_rect(fill = "#F7F7F7", color = "#222222", linewidth = 0.8),
    strip.text = element_text(face = "bold", size = 11.5, color = "#222222", margin = margin(t = 3, b = 3)),
    plot.title = element_text(face = "bold", size = 12.5, hjust = 0, margin = margin(b = 4)),
    legend.position = "top",
    legend.justification = "right",
    legend.title = element_blank(),
    legend.text = element_text(face = "bold", size = 11),
    legend.key.size = unit(3.5, "mm"),
    legend.margin = margin(b = -2),
    plot.margin = margin(t = 4, r = 6, b = 4, l = 4)
  ) +
  labs(title = "Signaling Role Shift", x = "Outgoing Strength", y = "Incoming Strength")

ggsave("Figure_Signaling_Role_Vectors_Vertical_Optimized.png", plot = p_vector_roles_vertical, width = 3.3, height = 8.4, dpi = 300, bg = "white")


# --- FIGURE 5: CELL-SPECIFIC PATHWAY DYNAMICS ---
format_dynamics_scatter <- function(ct_name) {
  p_base <- netAnalysis_signalingChanges_scatter(cellchat.merged, idents.use = ct_name)
  df <- p_base$data %>% mutate(Enrichment = ifelse(outgoing + incoming > 0, "Tissue", "Blood"))
  
  ggplot(df, aes(x = outgoing, y = incoming, label = labels, color = Enrichment)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "#888888", linewidth = 0.6) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#888888", linewidth = 0.6) +
    geom_point(size = 3.5, alpha = 0.85) +
    scale_color_manual(values = comp_cols) +
    geom_text_repel(
      size = 3.6, fontface = "bold", box.padding = 0.6, point.padding = 0.3,
      max.overlaps = Inf, segment.color = "#777777", segment.size = 0.35, bg.color = "white", bg.r = 0.15
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 14, margin = margin(b = 10)),
      axis.text = element_text(face = "bold", color = "#222222", size = 10),
      axis.title = element_text(face = "bold", size = 11.5),
      panel.grid.major = element_line(color = "#EBEBEB", linewidth = 0.4),
      panel.border = element_rect(color = "#222222", fill = NA, linewidth = 0.8),
      legend.position = "none",
      aspect.ratio = 1,
      plot.margin = margin(t = 10, r = 10, b = 10, l = 10)
    ) +
    labs(title = ct_name, x = "Differential Outgoing Strength", y = "Differential Incoming Strength")
}

p_mono_clean   <- format_dynamics_scatter("Monocytes")
p_neutro_clean <- format_dynamics_scatter("Neutrophils")
p_nk_clean     <- format_dynamics_scatter("NK Cells")
p_tcell_clean  <- format_dynamics_scatter("T Cells")

pathway_dynamics_grid <- (p_mono_clean | p_neutro_clean) / (p_nk_clean | p_tcell_clean) +
  plot_annotation(tag_levels = 'A') & 
  theme(plot.tag = element_text(size = 18, face = "bold"))

ggsave("Figure_Signaling_Dynamics_Grid.png", plot = pathway_dynamics_grid, width = 11, height = 11, dpi = 300, bg = "white")


# --- FIGURE 6: L-R BUBBLE PLOT TO T CELLS ---
p_base <- netVisual_bubble(
  cellchat.merged, 
  sources.use = c("Monocytes", "Neutrophils", "NK Cells"),
  targets.use = "T Cells",
  comparison  = c(1, 2),
  remove.isolate = TRUE
)

bubble_df <- p_base$data %>%
  mutate(
    Sender = sub(" ->.*", "", source.target),
    Compartment = factor(
      ifelse(grepl("Tissue", dataset) | grepl("Tissue", source.target), "Tissue", "Blood"),
      levels = c("Blood", "Tissue")
    )
  )

if (!"pathway_name" %in% colnames(bubble_df) || any(is.na(bubble_df$pathway_name))) {
  bubble_df <- bubble_df %>%
    left_join(
      CellChatDB.human$interaction %>% dplyr::select(interaction_name, pathway_name) %>% distinct(),
      by = "interaction_name"
    )
}

active_pairs <- bubble_df %>%
  group_by(interaction_name_2) %>%
  filter(any(prob > 0)) %>%
  pull(interaction_name_2) %>%
  unique()

bubble_df <- bubble_df %>% filter(interaction_name_2 %in% active_pairs)

ranknet_pathway_order <- c("MHC-I", "MIF", "JAM", "LCK", "ICAM", "CD99", "CLEC", "GALECTIN", "APP", "ADGRE", "CypA")
present_pathways     <- intersect(ranknet_pathway_order, unique(bubble_df$pathway_name))
other_pathways       <- setdiff(unique(bubble_df$pathway_name), ranknet_pathway_order)
final_pathway_levels <- c(present_pathways, other_pathways)

bubble_df <- bubble_df %>%
  mutate(pathway_name = factor(pathway_name, levels = final_pathway_levels)) %>%
  arrange(pathway_name, interaction_name_2) %>%
  mutate(interaction_name_2 = factor(interaction_name_2, levels = rev(unique(interaction_name_2))))

shared_breaks <- c(0.05, 0.10, 0.15, 0.20, 0.25)

p_bubble_boxed_split <- ggplot(bubble_df, aes(x = Sender, y = interaction_name_2)) +
  geom_point(aes(size = prob, fill = prob), shape = 21, color = "#222222", stroke = 0.4) +
  facet_grid2(pathway_name ~ Compartment, scales = "free", space = "free", switch = "y") +
  scale_y_discrete(position = "right") +
  scale_fill_viridis_c(
    option = "plasma", direction = 1, name = "Commun. Prob.",
    breaks = shared_breaks, guide = guide_legend(override.aes = list(shape = 21, color = "#222222", stroke = 0.5))
  ) +
  scale_size_continuous(range = c(2.0, 6.0), name = "Commun. Prob.", breaks = shared_breaks, guide = guide_legend()) +
  theme_classic(base_size = 11) +
  theme(
    panel.border = element_rect(color = "#222222", fill = NA, linewidth = 0.7),
    panel.grid.major = element_line(color = "#EFEFEF", linewidth = 0.35),
    panel.spacing.x = unit(4, "mm"),
    panel.spacing.y = unit(1.8, "mm"),
    axis.line = element_blank(),
    strip.background = element_rect(fill = "#F2F2F2", color = "#222222", linewidth = 0.7),
    strip.text.x = element_text(face = "bold", size = 11, color = "#222222", margin = margin(t = 4, b = 4)),
    strip.text.y.left = element_text(face = "bold", size = 9.5, color = "#222222", angle = 0, hjust = 0.5),
    strip.placement = "outside",
    axis.text.x = element_text(angle = 35, hjust = 1, color = "#222222", face = "bold", size = 10),
    axis.text.y.right = element_text(color = "#222222", face = "bold", size = 8.8, margin = margin(l = 6)),
    axis.title = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 13, margin = margin(b = 10)),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 9.5),
    legend.text = element_text(size = 8.5),
    legend.key = element_blank(),
    plot.margin = margin(t = 8, r = 10, b = 8, l = 6)
  ) +
  labs(title = "Signaling to T Cells")

ggsave("Figure_6_Pathway_Blocks_RightLabels.png", plot = p_bubble_boxed_split, width = 8.2, height = 10.2, dpi = 300, bg = "white")


# --- NEUTROPHIL-CENTRIC SIGNALING DUO ---
other_lineages   <- c("Monocytes", "NK Cells", "T Cells")
focal_candidates <- c("CXCL", "CCL", "IL1", "MIF", "ANNEXIN", "ICAM", "JAM", "CD99", "CLEC", "VISFATIN", "GALECTIN", "APP", "CypA", "TNF")

detected_pathways <- unique(unlist(lapply(cellchat.merged@netP, function(x) x$pathways)))
focal_pathways    <- intersect(focal_candidates, detected_pathways)

prepare_bubble_df_with_blood <- function(cellchat_obj, sources, targets, focal_paths, is_incoming = TRUE) {
  p_base <- netVisual_bubble(
    cellchat_obj, sources.use = sources, targets.use = targets,
    signaling = focal_paths, comparison = c(1, 2), remove.isolate = FALSE
  )
  df <- p_base$data
  df <- df %>% mutate(
    Partner = if (is_incoming) sub(" ->.*", "", source.target) else sub(" \\(.*", "", sub(".*-> ", "", source.target)),
    Compartment = factor(ifelse(grepl("Tissue", dataset) | grepl("Tissue", source.target), "Tissue", "Blood"), levels = c("Blood", "Tissue"))
  )
  
  if (!"pathway_name" %in% colnames(df)) {
    df <- df %>% left_join(CellChatDB.human$interaction %>% dplyr::select(interaction_name_2, pathway_name) %>% distinct(), by = "interaction_name_2")
  }
  
  df %>%
    group_by(interaction_name_2) %>%
    filter(any(prob > 0)) %>%
    ungroup()
}

df_incoming <- prepare_bubble_df_with_blood(cellchat.merged, sources = other_lineages, targets = "Neutrophils", focal_paths = focal_pathways, is_incoming = TRUE)
df_outgoing <- prepare_bubble_df_with_blood(cellchat.merged, sources = "Neutrophils", targets = other_lineages, focal_paths = focal_pathways, is_incoming = FALSE)

order_interactions <- function(df, p_order) {
  present_p <- intersect(p_order, unique(df$pathway_name))
  other_p   <- setdiff(unique(df$pathway_name), p_order)
  df %>%
    mutate(pathway_name = factor(pathway_name, levels = c(present_p, other_p))) %>%
    arrange(pathway_name, interaction_name_2) %>%
    mutate(interaction_name_2 = factor(interaction_name_2, levels = rev(unique(interaction_name_2))))
}

df_incoming <- order_interactions(df_incoming, focal_candidates)
df_outgoing <- order_interactions(df_outgoing, focal_candidates)

p_incoming <- ggplot(df_incoming %>% filter(prob > 0), aes(x = Partner, y = interaction_name_2)) +
  geom_point(aes(size = prob, fill = prob), shape = 21, color = "#222222", stroke = 0.4) +
  facet_grid2(pathway_name ~ Compartment, scales = "free_y", space = "free_y", drop = FALSE, switch = "y") +
  scale_y_discrete(position = "right") +
  scale_x_discrete(drop = FALSE) +
  scale_fill_viridis_c(option = "plasma", direction = 1, name = "Commun. Prob.", breaks = shared_breaks, guide = guide_legend(override.aes = list(shape = 21, stroke = 0.5))) +
  scale_size_continuous(range = c(2.0, 6.0), name = "Commun. Prob.", breaks = shared_breaks, guide = guide_legend()) +
  theme_classic(base_size = 11) +
  theme(
    panel.border = element_rect(color = "#222222", fill = NA, linewidth = 0.7),
    panel.grid.major = element_line(color = "#EFEFEF", linewidth = 0.35),
    strip.background = element_rect(fill = "#F2F2F2", color = "#222222", linewidth = 0.7),
    strip.text.x = element_text(face = "bold", size = 10.5, color = "#222222"),
    strip.text.y.left = element_text(face = "bold", size = 9, color = "#222222", angle = 0, hjust = 0.5),
    strip.placement = "outside",
    axis.text.x = element_text(angle = 35, hjust = 1, color = "#222222", face = "bold", size = 9.5),
    axis.text.y.right = element_text(color = "#222222", face = "bold", size = 8.5),
    axis.title = element_blank(),
    legend.position = "none"
  ) +
  labs(title = "Signaling to Neutrophils (Incoming)")

p_outgoing <- ggplot(df_outgoing %>% filter(prob > 0), aes(x = Partner, y = interaction_name_2)) +
  geom_point(aes(size = prob, fill = prob), shape = 21, color = "#222222", stroke = 0.4) +
  facet_grid2(pathway_name ~ Compartment, scales = "free_y", space = "free_y", drop = FALSE, switch = "y") +
  scale_y_discrete(position = "right") +
  scale_x_discrete(drop = FALSE) +
  scale_fill_viridis_c(option = "plasma", direction = 1, name = "Commun. Prob.", breaks = shared_breaks, guide = guide_legend(override.aes = list(shape = 21, stroke = 0.5))) +
  scale_size_continuous(range = c(2.0, 6.0), name = "Commun. Prob.", breaks = shared_breaks, guide = guide_legend()) +
  theme_classic(base_size = 11) +
  theme(
    panel.border = element_rect(color = "#222222", fill = NA, linewidth = 0.7),
    panel.grid.major = element_line(color = "#EFEFEF", linewidth = 0.35),
    strip.background = element_rect(fill = "#F2F2F2", color = "#222222", linewidth = 0.7),
    strip.text.x = element_text(face = "bold", size = 10.5, color = "#222222"),
    strip.text.y.left = element_text(face = "bold", size = 9, color = "#222222", angle = 0, hjust = 0.5),
    strip.placement = "outside",
    axis.text.x = element_text(angle = 35, hjust = 1, color = "#222222", face = "bold", size = 9.5),
    axis.text.y.right = element_text(color = "#222222", face = "bold", size = 8.5),
    axis.title = element_blank(),
    legend.position = "right"
  ) +
  labs(title = "Signaling from Neutrophils (Outgoing)")

p_neutrophil_duo_blood <- p_incoming + p_outgoing + plot_layout(widths = c(1, 1.15))
ggsave("Figure_Neutrophil_Bidirectional_Blood_Tissue.png", plot = p_neutrophil_duo_blood, width = 16.0, height = 11.0, dpi = 300, bg = "white")


# --- IGRAPH CIRCLE PLOT ---
get_pathway_matrix_fixed <- function(object, pathway.name, cell.names) {
  total.mat <- matrix(0, nrow = length(cell.names), ncol = length(cell.names), dimnames = list(cell.names, cell.names))
  interactions <- rownames(object@DB$interaction)
  pathway.pairs <- interactions[object@DB$interaction$pathway_name == pathway.name]
  active.pairs  <- intersect(pathway.pairs, dimnames(object@net$prob)[[3]])
  
  if (length(active.pairs) > 0) {
    for (pair in active.pairs) {
      pair.mat <- object@net$prob[,, pair]
      shared.rows <- intersect(rownames(pair.mat), cell.names)
      shared.cols <- intersect(colnames(pair.mat), cell.names)
      if (length(shared.rows) > 0 && length(shared.cols) > 0) {
        total.mat[shared.rows, shared.cols] <- total.mat[shared.rows, shared.cols] + pair.mat[shared.rows, shared.cols]
      }
    }
  }
  return(total.mat)
}

clean.blood  <- get_pathway_matrix_fixed(cellchat.blood, "MHC-I", lineage_levels)
clean.tissue <- get_pathway_matrix_fixed(cellchat.tissue, "MHC-I", lineage_levels)
matrix.diff  <- clean.tissue - clean.blood
abs_diff     <- abs(matrix.diff)

g <- graph_from_adjacency_matrix(abs_diff, mode = "directed", weighted = TRUE, diag = FALSE)

edge_list <- as_edgelist(g, names = TRUE)
edge_colors <- character(nrow(edge_list))
if (nrow(edge_list) > 0) {
  for (i in seq_len(nrow(edge_list))) {
    val <- matrix.diff[edge_list[i, 1], edge_list[i, 2]]
    edge_colors[i] <- if (val > 0) comp_cols["Tissue"] else if (val < 0) comp_cols["Blood"] else NA
  }
}
E(g)$color <- scales::alpha(edge_colors, 0.75)

max_abs_weight <- max(abs_diff, na.rm = TRUE)
E(g)$width <- if (!is.na(max_abs_weight) && max_abs_weight > 0) 1.5 + (E(g)$weight / max_abs_weight) * 6 else 1
E(g)$arrow.size  <- 0.45
E(g)$arrow.width <- 1.1

coord_df <- data.frame(
  name = c("Neutrophils", "NK Cells", "Monocytes", "T Cells"),
  x    = c(0, -1, 1, 0),
  y    = c(1, 0, 0, -1)
)
matched_coords <- as.matrix(coord_df[match(V(g)$name, coord_df$name), c("x", "y")])

V(g)$size        <- 36
V(g)$color       <- lineage_cols[V(g)$name]
V(g)$label       <- c("Neutrophils" = "PMN", "NK Cells" = "NK", "Monocytes" = "Mono", "T Cells" = "T")[V(g)$name]
V(g)$label.color <- "white"
V(g)$label.font  <- 2
V(g)$label.cex   <- 1.0

png("Figure_igraph_Differential_MHC-I.png", width = 6.5, height = 6.5, units = "in", res = 300)
par(mar = c(2, 2, 4, 2), xpd = TRUE)
plot(
  g, 
  layout             = matched_coords,
  vertex.frame.color = "grey30",
  vertex.label.dist  = 0,
  edge.curved        = 0.2,
  main               = "MHC-I Differential (Tissue vs Blood)"
)
legend(
  "bottomright", 
  legend = c("Enriched in Tissue", "Enriched in Blood"), 
  col    = c(comp_cols["Tissue"], comp_cols["Blood"]), 
  lwd    = 3, bty = "n", cex = 0.85
)
dev.off()

# Console Verification Metrics
diff_weight_final <- cellchat.merged@net$Tissue$weight - cellchat.merged@net$Blood$weight
cat("\n--- POST-RUN EQUALIZED DIFFERENTIAL WEIGHT MATRIX (TISSUE - BLOOD) ---\n")
print(round(diff_weight_final, 4))
# ===== End of file: tempcdexpansion.R =====

# ===== Start of file: Untitled1.R =====
library(dplyr)

# Define the base directory
base_dir <- "C:/Users/zachary.vanroy.UNMC_DOMAIN/OneDrive - University of Nebraska Medical Center/Zach's Lab Stuff (Migrated)/Experuments (Migrated)/X031 PJICranio scRNA-seq/Cell Annotation"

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
write.csv(blood_table, file.path(base_dir, "Pooled_Blood_Composition.csv"), row.names = FALSE)
write.csv(tissue_table, file.path(base_dir, "Pooled_Tissue_Composition.csv"), row.names = FALSE)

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
  ggsave(paste0("Pie_Chart_", clean_name, ".png"), plot = p, width = 7, height = 4.5, dpi = 300, bg = "white")
  
  plot_list[[lineage]] <- p
}

# -----------------------------------------------------------------------------
# 3. COMBINE ALL 5 INTO A SINGLE MULTI-PANEL FIGURE
# -----------------------------------------------------------------------------
combined_pies <- wrap_plots(plot_list, ncol = 3)
ggsave("Figure_Supplemental_Fine_Subtypes_All_Lineages.png", 
       plot = combined_pies, width = 18, height = 10, dpi = 300, bg = "white")

print("Generated pie charts for all lineages successfully!")
# ===== End of file: Untitled1.R =====

# ===== Start of file: Untitled2.R =====
# =============================================================================
# EXPANDED SYNOVIAL IMMUNE CELLCHAT: G-MDSC, PMN, MONOCYTES, CD4, CD8, NK
# =============================================================================

suppressPackageStartupMessages({
  library(CellChat)
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ComplexHeatmap)
})

# -----------------------------------------------------------------------------
# 1. ANNOTATE COMPLETE IMMUNE COHORTS IN GLOBAL SEURAT OBJECT
# -----------------------------------------------------------------------------
pji_seurat$CellChat_Expanded_Group <- as.character(pji_seurat$labels)

# 1. Map PMN clusters from pmn_subset (res 0.15)
c1_barcodes <- colnames(pmn_subset)[pmn_subset$seurat_clusters == "1"]
c2_barcodes <- colnames(pmn_subset)[pmn_subset$seurat_clusters == "2"]
other_pmn   <- colnames(pmn_subset)[!pmn_subset$seurat_clusters %in% c("1", "2")]

pji_seurat$CellChat_Expanded_Group[colnames(pji_seurat) %in% other_pmn]   <- "Other PMNs"
pji_seurat$CellChat_Expanded_Group[colnames(pji_seurat) %in% c1_barcodes] <- "C1: G-MDSC"
pji_seurat$CellChat_Expanded_Group[colnames(pji_seurat) %in% c2_barcodes] <- "C2: Mature PMN"

# 2. Map T-cell subsets from fine_labels
is_cd4 <- grepl("CD4|Treg|Helper|Th1|Th2|Th17", pji_seurat$fine_labels, ignore.case = TRUE)
is_cd8 <- grepl("CD8|Cytotoxic", pji_seurat$fine_labels, ignore.case = TRUE)
pji_seurat$CellChat_Expanded_Group[is_cd4] <- "CD4+ T Cells"
pji_seurat$CellChat_Expanded_Group[is_cd8] <- "CD8+ T Cells"

# 3. Map NK Cells
is_nk <- grepl("NK|Natural[ _]Killer", pji_seurat$fine_labels, ignore.case = TRUE) | 
  (grepl("NK", pji_seurat$labels, ignore.case = TRUE) & !is_cd4 & !is_cd8)
pji_seurat$CellChat_Expanded_Group[is_nk] <- "NK Cells"

# 4. Map Monocytes / Macrophages
is_mono <- grepl("Mono|Macrophage", pji_seurat$labels, ignore.case = TRUE) | 
  grepl("Mono|Macrophage", pji_seurat$fine_labels, ignore.case = TRUE)
pji_seurat$CellChat_Expanded_Group[is_mono] <- "Monocytes/Macs"

# -----------------------------------------------------------------------------
# 2. SUBSET SYNOVIAL TISSUE & VERIFY CELL COUNTS
# -----------------------------------------------------------------------------
expanded_cohort <- c("C1: G-MDSC", "C2: Mature PMN", "Monocytes/Macs", "CD4+ T Cells", "CD8+ T Cells", "NK Cells")

tissue_expanded_seurat <- subset(
  pji_seurat,
  subset = Compartment == "Tissue" & CellChat_Expanded_Group %in% expanded_cohort
)
tissue_expanded_seurat$CellChat_Expanded_Group <- factor(
  tissue_expanded_seurat$CellChat_Expanded_Group,
  levels = expanded_cohort
)

cat("\n=== EXPANDED SYNOVIAL CELL COUNTS FOR CELLCHAT ===\n")
print(table(tissue_expanded_seurat$CellChat_Expanded_Group))

# Consolidate assay layers
DefaultAssay(tissue_expanded_seurat) <- "RNA"
if (inherits(tissue_expanded_seurat[["RNA"]], "Assay5")) {
  tissue_expanded_seurat[["RNA"]] <- JoinLayers(tissue_expanded_seurat[["RNA"]])
}

# -----------------------------------------------------------------------------
# 3. BUILD CELLCHAT OBJECT & INFER INTERCELLULAR NETWORK
# -----------------------------------------------------------------------------
cc_expanded <- createCellChat(
  object   = tissue_expanded_seurat,
  group.by = "CellChat_Expanded_Group",
  assay    = "RNA"
)

cc_expanded@DB <- CellChatDB.human

cc_expanded <- subsetData(cc_expanded)
cc_expanded <- identifyOverExpressedGenes(cc_expanded)
cc_expanded <- identifyOverExpressedInteractions(cc_expanded)

cc_expanded <- computeCommunProb(cc_expanded, type = "triMean")
cc_expanded <- filterCommunication(cc_expanded, min.cells = 10)
cc_expanded <- computeCommunProbPathway(cc_expanded)
cc_expanded <- aggregateNet(cc_expanded)

# -----------------------------------------------------------------------------
# 4. DIRECTED CROSSTALK: C1 & C2 TO ALL EFFECTOR LYMPHOCYTES & MYELOID CELLS
# -----------------------------------------------------------------------------
senders_use   <- c("C1: G-MDSC", "C2: Mature PMN")
receivers_use <- c("CD4+ T Cells", "CD8+ T Cells", "NK Cells", "Monocytes/Macs")

df_expanded_crosstalk <- subsetCommunication(
  cc_expanded,
  sources.use = senders_use,
  targets.use = receivers_use
) %>%
  arrange(desc(prob))

write.csv(df_expanded_crosstalk, "Table_CellChat_Expanded_Synovial_Interactions.csv", row.names = FALSE)
cat(sprintf("\nExtracted %d interactions directed from PMNs to target immune cells.\n", nrow(df_expanded_crosstalk)))

# -----------------------------------------------------------------------------
# 5. FIGURE 1: MULTI-TARGET BUBBLE PLOT ACROSS KEY IMMUNOMODULATORY AXES
# -----------------------------------------------------------------------------
key_axes <- intersect(
  c("MIF", "MHC-I", "CLEC", "GALECTIN", "TGFb", "CXCL", "CCL", "ANNEXIN", "ALCAM", "ADGRE5", "ICAM", "OSM"),
  cc_expanded@netP$pathways
)

p_expanded_bubble <- netVisual_bubble(
  cc_expanded,
  sources.use    = senders_use,
  targets.use    = receivers_use,
  signaling      = key_axes,
  remove.isolate = FALSE
) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x     = element_text(angle = 45, hjust = 1, face = "bold", size = 9),
    axis.text.y     = element_text(face = "bold.italic", size = 8.5),
    plot.title      = element_text(face = "bold", hjust = 0.5, size = 13),
    panel.border    = element_rect(color = "#222222", fill = NA, linewidth = 0.85),
    legend.position = "right"
  ) +
  labs(
    title = "Synovial Crosstalk: C1 (G-MDSC) vs. C2 (Mature PMN) -> Immune Targets",
    x     = "Ligand-Receptor Interaction",
    y     = "Sender -> Receiver Pair"
  )

ggsave(
  "Figure_CellChat_Expanded_Synovial_Bubble.png",
  plot   = p_expanded_bubble,
  width  = 12.0,
  height = 9.0,
  dpi    = 300,
  bg     = "white"
)

# -----------------------------------------------------------------------------
# 6. FIGURE 2: AGGREGATE NETWORK CIRCLE PLOTS (INTERACTION WEIGHTS)
# -----------------------------------------------------------------------------
pdf("Figure_CellChat_Expanded_Network_Circle.pdf", width = 9.0, height = 9.0)
mat <- cc_expanded@net$weight
par(mfrow = c(1, 1), mar = c(1, 1, 2, 1))
netVisual_circle(
  mat,
  weight.scale    = TRUE,
  label.edge      = FALSE,
  title.name      = "Synovial Immune Cell-Cell Interaction Strength",
  vertex.label.cex = 1.0
)
dev.off()

cat("\nAnalysis complete. Outputs saved:\n")
cat(" - Table_CellChat_Expanded_Synovial_Interactions.csv\n")
cat(" - Figure_CellChat_Expanded_Synovial_Bubble.png\n")
cat(" - Figure_CellChat_Expanded_Network_Circle.pdf\n")

# =============================================================================
# PAIRED SYNOVIAL DIFFERENTIAL CROSSTALK: OUTGOING VS. INCOMING (TOP 8)
# G-MDSC (C1) vs. Mature PMN (C2)
# =============================================================================

suppressPackageStartupMessages({
  library(CellChat)
  library(ComplexHeatmap)
  library(circlize)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(grid)
})

# -----------------------------------------------------------------------------
# 1. EXTRACT FULL BIDIRECTIONAL INTERACTIONS & STANDARDIZE NOMENCLATURE
# -----------------------------------------------------------------------------
df_all <- subsetCommunication(cc_expanded) %>%
  mutate(
    source = ifelse(grepl("Mono", source, ignore.case = TRUE), "Mono", as.character(source)),
    target = ifelse(grepl("Mono", target, ignore.case = TRUE), "Mono", as.character(target)),
    source = recode(source, "CD4+ T Cells" = "CD4+", "CD8+ T Cells" = "CD8+", "NK Cells" = "NK"),
    target = recode(target, "CD4+ T Cells" = "CD4+", "CD8+ T Cells" = "CD8+", "NK Cells" = "NK")
  )

target_order <- c("Mono", "CD4+", "CD8+", "NK")

# Mathematical expressions for horizontal column labels
col_exprs <- c(
  expression(bold("Mono")),
  expression(bold("CD4"^"+")),
  expression(bold("CD8"^"+")),
  expression(bold("NK"))
)

panel_w <- 6.2
panel_h <- 6.0

# -----------------------------------------------------------------------------
# 2. PANEL A: OUTGOING DIFFERENTIAL SIGNALING (C1 Outgoing - C2 Outgoing)
# -----------------------------------------------------------------------------
pw_out <- df_all %>%
  filter(source %in% c("C1: G-MDSC", "C2: Mature PMN") & target %in% target_order) %>%
  group_by(source, target, pathway_name) %>%
  summarise(Total_Prob = sum(prob), .groups = "drop") %>%
  tidyr::pivot_wider(
    names_from  = source,
    values_from = Total_Prob,
    values_fill = 0
  ) %>%
  mutate(Delta_Prob = `C1: G-MDSC` - `C2: Mature PMN`) %>%
  dplyr::select(pathway_name, target, Delta_Prob) %>%
  tidyr::pivot_wider(
    names_from  = target,
    values_from = Delta_Prob,
    values_fill = 0
  ) %>%
  tibble::column_to_rownames("pathway_name") %>%
  as.matrix()

pw_out <- pw_out[, intersect(target_order, colnames(pw_out)), drop = FALSE]
active_out <- rownames(pw_out)[rowSums(abs(pw_out)) >= 0.001]
pw_out <- pw_out[active_out, , drop = FALSE]

max_out <- round(max(abs(pw_out)), 1)
col_out <- colorRamp2(c(-max_out, 0, max_out), c("#2166AC", "#FFFFFF", "#B2182B"))

ht_out <- Heatmap(
  pw_out,
  name             = "Delta_Prob",
  col              = col_out,
  cluster_rows     = TRUE,
  show_row_dend    = FALSE,
  row_names_side   = "left",
  cluster_columns  = FALSE,
  show_column_dend = FALSE,
  column_labels    = col_exprs,
  row_names_gp     = gpar(fontface = "bold", fontsize = 10, col = "#111111"),
  column_names_gp  = gpar(fontsize = 10.5, col = "#111111"),
  column_names_rot = 0,
  column_names_centered = TRUE,
  border           = TRUE,
  rect_gp          = gpar(col = "grey85", lwd = 0.6),
  column_title     = "Target Receiver Lineage",
  column_title_gp  = gpar(fontface = "bold", fontsize = 11),
  column_title_side = "bottom",
  heatmap_legend_param = list(
    title          = expression(bold(Delta * " Prob")),
    title_gp       = gpar(fontsize = 9.5, fontface = "bold"),
    labels_gp      = gpar(fontsize = 8.5),
    legend_height  = unit(3.0, "cm"),
    grid_width     = unit(0.4, "cm"),
    at             = c(-max_out, 0, max_out),
    labels         = c(paste0("-", max_out), "0", paste0("+", max_out))
  )
)

# Export Outgoing Panel
pdf("Figure_PanelA_Differential_Outgoing_Signaling.pdf", width = panel_w, height = panel_h)
draw(
  ht_out,
  column_title = "Differential Outgoing Signaling: G-MDSC vs. Mature PMN",
  column_title_gp = gpar(fontface = "bold", fontsize = 12.5),
  padding = unit(c(6, 26, 18, 14), "mm")
)
dev.off()

png("Figure_PanelA_Differential_Outgoing_Signaling.png", width = panel_w, height = panel_h, units = "in", res = 300)
draw(
  ht_out,
  column_title = "Differential Outgoing Signaling: G-MDSC vs. Mature PMN",
  column_title_gp = gpar(fontface = "bold", fontsize = 12.5),
  padding = unit(c(6, 26, 18, 14), "mm")
)
dev.off()

# -----------------------------------------------------------------------------
# 3. PANEL B: INCOMING DIFFERENTIAL SIGNALING (TOP 8 PATHWAYS)
# -----------------------------------------------------------------------------
pw_in_full <- df_all %>%
  filter(target %in% c("C1: G-MDSC", "C2: Mature PMN") & source %in% target_order) %>%
  group_by(source, target, pathway_name) %>%
  summarise(Total_Prob = sum(prob), .groups = "drop") %>%
  tidyr::pivot_wider(
    names_from  = target,
    values_from = Total_Prob,
    values_fill = 0
  ) %>%
  mutate(Delta_Prob = `C1: G-MDSC` - `C2: Mature PMN`) %>%
  dplyr::select(pathway_name, source, Delta_Prob) %>%
  tidyr::pivot_wider(
    names_from  = source,
    values_from = Delta_Prob,
    values_fill = 0
  ) %>%
  tibble::column_to_rownames("pathway_name") %>%
  as.matrix()

pw_in_full <- pw_in_full[, intersect(target_order, colnames(pw_in_full)), drop = FALSE]

# Rank pathways by total absolute divergence (|C1 - C2|) across all senders and take top 8
pathway_divergence_rank <- sort(rowSums(abs(pw_in_full)), decreasing = TRUE)
top8_pathways <- names(pathway_divergence_rank)[seq_len(min(8, length(pathway_divergence_rank)))]
pw_in <- pw_in_full[top8_pathways, , drop = FALSE]

cat("\nTop 8 Divergent Incoming Pathways Selected:\n")
print(top8_pathways)

max_in <- round(max(abs(pw_in)), 1)
# Ensure non-zero symmetric scale even if values are small
if (max_in == 0) max_in <- 0.1

col_in <- colorRamp2(c(-max_in, 0, max_in), c("#2166AC", "#FFFFFF", "#B2182B"))

ht_in <- Heatmap(
  pw_in,
  name             = "Delta_Prob",
  col              = col_in,
  cluster_rows     = TRUE,
  show_row_dend    = FALSE,
  row_names_side   = "left",
  cluster_columns  = FALSE,
  show_column_dend = FALSE,
  column_labels    = col_exprs,
  row_names_gp     = gpar(fontface = "bold", fontsize = 10, col = "#111111"),
  column_names_gp  = gpar(fontsize = 10.5, col = "#111111"),
  column_names_rot = 0,
  column_names_centered = TRUE,
  border           = TRUE,
  rect_gp          = gpar(col = "grey85", lwd = 0.6),
  column_title     = "Source Sender Lineage",
  column_title_gp  = gpar(fontface = "bold", fontsize = 11),
  column_title_side = "bottom",
  heatmap_legend_param = list(
    title          = expression(bold(Delta * " Prob")),
    title_gp       = gpar(fontsize = 9.5, fontface = "bold"),
    labels_gp      = gpar(fontsize = 8.5),
    legend_height  = unit(3.0, "cm"),
    grid_width     = unit(0.4, "cm"),
    at             = c(-max_in, 0, max_in),
    labels         = c(paste0("-", max_in), "0", paste0("+", max_in))
  )
)

# Export Incoming Panel (Top 8 Pathways)
pdf("Figure_PanelB_Differential_Incoming_Signaling.pdf", width = panel_w, height = panel_h)
draw(
  ht_in,
  column_title = "Differential Incoming Signaling: G-MDSC vs. Mature PMN (Top 8)",
  column_title_gp = gpar(fontface = "bold", fontsize = 12.5),
  padding = unit(c(6, 26, 18, 14), "mm")
)
dev.off()

png("Figure_PanelB_Differential_Incoming_Signaling.png", width = panel_w, height = panel_h, units = "in", res = 300)
draw(
  ht_in,
  column_title = "Differential Incoming Signaling: G-MDSC vs. Mature PMN",
  column_title_gp = gpar(fontface = "bold", fontsize = 12.5),
  padding = unit(c(6, 26, 18, 14), "mm")
)
dev.off()

cat("\n=======================================================\n")
cat("SUCCESSFULLY EXPORTED PAIRED DIFFERENTIAL PANELS:\n")
cat(" 1. Figure_PanelA_Differential_Outgoing_Signaling.pdf / .png\n")
cat(" 2. Figure_PanelB_Differential_Incoming_Signaling.pdf / .png\n")
cat("=======================================================\n")


# =============================================================================
# PAIRED DIFFERENTIAL LOLLIPOP PLOTS: OUTGOING VS. INCOMING L-R CROSSTALK
# Panel A: Outgoing (C1 vs. C2 Senders -> Targets)
# Panel B: Incoming (Sources -> C1 vs. C2 Receivers)
# =============================================================================

suppressPackageStartupMessages({
  library(CellChat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

# -----------------------------------------------------------------------------
# 1. STANDARDIZE NOMENCLATURE & SUBSET BIDIRECTIONAL INTERACTIONS
# -----------------------------------------------------------------------------
df_all <- subsetCommunication(cc_expanded) %>%
  mutate(
    source = ifelse(grepl("Mono", source, ignore.case = TRUE), "Mono", as.character(source)),
    target = ifelse(grepl("Mono", target, ignore.case = TRUE), "Mono", as.character(target)),
    source = recode(source, "CD4+ T Cells" = "CD4+", "CD8+ T Cells" = "CD8+", "NK Cells" = "NK"),
    target = recode(target, "CD4+ T Cells" = "CD4+", "CD8+ T Cells" = "CD8+", "NK Cells" = "NK")
  )

target_order <- c("Mono", "CD4+", "CD8+", "NK")

# Common ggplot publication theme
theme_lollipop_pub <- function() {
  theme_classic(base_size = 11) +
    theme(
      axis.text.y        = element_text(face = "bold.italic", size = 8.5, color = "#111111"),
      axis.text.x        = element_text(face = "bold", size = 9, color = "#111111"),
      axis.title         = element_text(face = "bold", size = 10.5),
      strip.text         = element_text(face = "bold", size = 11),
      strip.background   = element_rect(fill = "#F2F2F2", color = "#222222", linewidth = 0.8),
      panel.border       = element_rect(color = "#222222", fill = NA, linewidth = 0.8),
      legend.position    = "top",
      legend.title       = element_text(face = "bold", size = 9),
      legend.text        = element_text(size = 8.5),
      legend.margin      = margin(b = 2),
      plot.title         = element_text(face = "bold", size = 12.5, hjust = 0.5),
      plot.subtitle      = element_text(size = 9.5, color = "grey30", hjust = 0.5, margin = margin(b = 6))
    )
}

# -----------------------------------------------------------------------------
# 2. PANEL A: OUTGOING DIFFERENTIAL L-R INTERACTIONS (C1 Outgoing - C2 Outgoing)
# -----------------------------------------------------------------------------
df_out_delta <- df_all %>%
  filter(source %in% c("C1: G-MDSC", "C2: Mature PMN") & target %in% target_order) %>%
  dplyr::select(source, target, interaction_name_2, prob, pval) %>%
  tidyr::pivot_wider(
    names_from  = source,
    values_from = c(prob, pval),
    values_fill = list(prob = 0, pval = 1)
  ) %>%
  mutate(
    Delta_Prob  = `prob_C1: G-MDSC` - `prob_C2: Mature PMN`,
    Max_Prob    = pmax(`prob_C1: G-MDSC`, `prob_C2: Mature PMN`),
    Significant = (`pval_C1: G-MDSC` < 0.05 | `pval_C2: Mature PMN` < 0.05),
    Target      = factor(target, levels = target_order),
    Enriched_In = case_when(
      Delta_Prob > 0.002  ~ "C1: G-MDSC Enriched",
      Delta_Prob < -0.002 ~ "C2: Mature PMN Enriched",
      TRUE                ~ "Equivalent"
    )
  ) %>%
  filter(Significant & abs(Delta_Prob) >= 0.001) %>%
  arrange(Target, Delta_Prob) %>%
  mutate(LR_Ordered = factor(paste(Target, interaction_name_2, sep = "___"), 
                             levels = paste(Target, interaction_name_2, sep = "___")))

p_out_lollipop <- ggplot(df_out_delta, aes(x = Delta_Prob, y = LR_Ordered, color = Enriched_In)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey55", linewidth = 0.75) +
  geom_segment(aes(x = 0, xend = Delta_Prob, y = LR_Ordered, yend = LR_Ordered), linewidth = 0.95) +
  geom_point(aes(size = Max_Prob), alpha = 0.95) +
  facet_wrap(
    ~ Target,
    scales   = "free_y",
    ncol     = 2,
    labeller = as_labeller(c(
      "Mono" = "Target: Mono",
      "CD4+" = "Target: CD4⁺",
      "CD8+" = "Target: CD8⁺",
      "NK"   = "Target: NK"
    ))
  ) +
  scale_y_discrete(labels = function(x) sub(".*___", "", x)) +
  scale_color_manual(values = c(
    "C1: G-MDSC Enriched"     = "#B2182B",
    "C2: Mature PMN Enriched" = "#2166AC",
    "Equivalent"              = "grey60"
  )) +
  scale_size_continuous(range = c(2.5, 5.5), name = "Max Prob") +
  theme_lollipop_pub() +
  labs(
    title    = expression(bold("Differential Outgoing Ligand–Receptor Interactions")),
    subtitle = "Positive (Red) = Enriched in G-MDSCs | Negative (Blue) = Enriched in Mature PMNs",
    x        = expression(bold(Delta * " Signaling Probability (" * P["C1: G-MDSC"] - P["C2: Mature PMN"] * ")")),
    y        = "Ligand - Receptor Interaction",
    color    = "Enrichment"
  )

# Export Outgoing
ggsave("Figure_PanelA_Differential_Outgoing_Lollipop.pdf", plot = p_out_lollipop, width = 10.5, height = 8.5)
ggsave("Figure_PanelA_Differential_Outgoing_Lollipop.png", plot = p_out_lollipop, width = 10.5, height = 8.5, dpi = 300)

# -----------------------------------------------------------------------------
# 3. PANEL B: INCOMING DIFFERENTIAL L-R INTERACTIONS (To C1 - To C2)
# -----------------------------------------------------------------------------
df_in_delta <- df_all %>%
  filter(target %in% c("C1: G-MDSC", "C2: Mature PMN") & source %in% target_order) %>%
  dplyr::select(source, target, interaction_name_2, prob, pval) %>%
  tidyr::pivot_wider(
    names_from  = target,
    values_from = c(prob, pval),
    values_fill = list(prob = 0, pval = 1)
  ) %>%
  mutate(
    Delta_Prob  = `prob_C1: G-MDSC` - `prob_C2: Mature PMN`,
    Max_Prob    = pmax(`prob_C1: G-MDSC`, `prob_C2: Mature PMN`),
    Significant = (`pval_C1: G-MDSC` < 0.05 | `pval_C2: Mature PMN` < 0.05),
    Source      = factor(source, levels = target_order),
    Enriched_In = case_when(
      Delta_Prob > 0.002  ~ "Targeting C1: G-MDSC",
      Delta_Prob < -0.002 ~ "Targeting C2: Mature PMN",
      TRUE                ~ "Equivalent"
    )
  ) %>%
  filter(Significant & abs(Delta_Prob) >= 0.001) %>%
  arrange(Source, Delta_Prob) %>%
  mutate(LR_Ordered = factor(paste(Source, interaction_name_2, sep = "___"), 
                             levels = paste(Source, interaction_name_2, sep = "___")))

p_in_lollipop <- ggplot(df_in_delta, aes(x = Delta_Prob, y = LR_Ordered, color = Enriched_In)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey55", linewidth = 0.75) +
  geom_segment(aes(x = 0, xend = Delta_Prob, y = LR_Ordered, yend = LR_Ordered), linewidth = 0.95) +
  geom_point(aes(size = Max_Prob), alpha = 0.95) +
  facet_wrap(
    ~ Source,
    scales   = "free_y",
    ncol     = 2,
    labeller = as_labeller(c(
      "Mono" = "Source: Mono",
      "CD4+" = "Source: CD4⁺",
      "CD8+" = "Source: CD8⁺",
      "NK"   = "Source: NK"
    ))
  ) +
  scale_y_discrete(labels = function(x) sub(".*___", "", x)) +
  scale_color_manual(values = c(
    "Targeting C1: G-MDSC"     = "#B2182B",
    "Targeting C2: Mature PMN" = "#2166AC",
    "Equivalent"               = "grey60"
  )) +
  scale_size_continuous(range = c(2.5, 5.5), name = "Max Prob") +
  theme_lollipop_pub() +
  labs(
    title    = expression(bold("Differential Incoming Ligand–Receptor Interactions")),
    subtitle = "Positive (Red) = Preferentially Engages G-MDSCs | Negative (Blue) = Preferentially Engages Mature PMNs",
    x        = expression(bold(Delta * " Signaling Probability (" * P["-> C1: G-MDSC"] - P["-> C2: Mature PMN"] * ")")),
    y        = "Ligand - Receptor Interaction",
    color    = "Target Preference"
  )

# Export Incoming
ggsave("Figure_PanelB_Differential_Incoming_Lollipop.pdf", plot = p_in_lollipop, width = 10.5, height = 8.5)
ggsave("Figure_PanelB_Differential_Incoming_Lollipop.png", plot = p_in_lollipop, width = 10.5, height = 8.5, dpi = 300)

cat("\n=======================================================\n")
cat("SUCCESSFULLY EXPORTED PAIRED DIFFERENTIAL LOLLIPOPS:\n")
cat(" 1. Figure_PanelA_Differential_Outgoing_Lollipop.pdf / .png\n")
cat(" 2. Figure_PanelB_Differential_Incoming_Lollipop.pdf / .png\n")
cat("=======================================================\n")
# ===== End of file: Untitled2.R =====

