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