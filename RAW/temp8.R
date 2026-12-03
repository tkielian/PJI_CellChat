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