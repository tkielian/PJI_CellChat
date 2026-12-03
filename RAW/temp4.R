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