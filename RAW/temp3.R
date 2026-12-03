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