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