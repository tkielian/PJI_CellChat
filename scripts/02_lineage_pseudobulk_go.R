# =============================================================================
# SCRIPT 02: LINEAGE-SPECIFIC PAIRED PSEUDOBULK DESeq2 & GO-BP ENRICHMENT
# Source scripts preserved verbatim:
#   - CellSpecificPseudobulk.R -> Supp. Fig. 5 (2x2 volcanos) & Supp. Fig. 6 (GO-BP)
#   - temp1.R                  -> Fig. 4B (CD4+ and CD8+ T-cell matched volcanos)
# =============================================================================

# Ensure output directories exist
for (d in c("intermediates", "figures", "tables")) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}


# Load harmonized Seurat object generated in Script 01
pji_seurat <- readRDS(file.path("intermediates", "pji_seurat_harmonized.rds"))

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
  write.csv(res_df, file.path("tables", csv_out), row.names = FALSE)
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
ggsave(file.path("figures", "Figure_Pseudobulk_DESeq2_2x2_Grid_Top20_MonocytesFirst.png"),
  plot   = final_volcano_composite,
  width  = 15.0,
  height = 13.5,
  dpi    = 300,
  bg     = "white"
)

ggsave(file.path("figures", "Figure_Pseudobulk_DESeq2_2x2_Grid_Top20_MonocytesFirst.svg"),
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
  csv_file <- file.path("tables", sprintf("DESeq2_%s_Matched_Donors_Tissue_vs_Blood.csv", file_suffix))
  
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
  write.csv(ego_df, file.path("tables", csv_out), row.names = FALSE)
  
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
ggsave(file.path("figures", "Figure_Pathway_Enrichment_Upregulated_2x2_Grid.png"),
  plot   = final_pathway_grid,
  width  = 16.0,
  height = 13.5,
  dpi    = 300,
  bg     = "white"
)

ggsave(file.path("figures", "Figure_Pathway_Enrichment_Upregulated_2x2_Grid.svg"),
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
  write.csv(res_df, file.path("tables", csv_file), row.names = FALSE)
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
