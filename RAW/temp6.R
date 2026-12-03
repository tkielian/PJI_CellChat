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