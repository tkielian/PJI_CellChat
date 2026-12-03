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