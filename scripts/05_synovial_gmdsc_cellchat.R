# =============================================================================
# SCRIPT 05: SYNOVIAL G-MDSC (C1) VS. MATURE PMN (C2) CELLCHAT CROSSTALK
# Source script preserved verbatim:
#   - Untitled2.R -> Fig. 5A-B (Differential heatmaps), Supp. Fig. 9 & 10 (Lollipops)
# =============================================================================

# Ensure output directories exist
for (d in c("intermediates", "figures", "tables")) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}


# Load checkpoints from Scripts 01 and 04
pji_seurat <- readRDS(file.path("intermediates", "pji_seurat_harmonized.rds"))
pmn_subset <- readRDS(file.path("intermediates", "pmn_cca_clustered.rds"))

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

write.csv(df_expanded_crosstalk, file.path("tables", "Table_CellChat_Expanded_Synovial_Interactions.csv"), row.names = FALSE)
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

ggsave(file.path("figures", "Figure_CellChat_Expanded_Synovial_Bubble.png"),
  plot   = p_expanded_bubble,
  width  = 12.0,
  height = 9.0,
  dpi    = 300,
  bg     = "white"
)

# -----------------------------------------------------------------------------
# 6. FIGURE 2: AGGREGATE NETWORK CIRCLE PLOTS (INTERACTION WEIGHTS)
# -----------------------------------------------------------------------------
pdf(file.path("figures", "Figure_CellChat_Expanded_Network_Circle.pdf"), width = 9.0, height = 9.0)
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
pdf(file.path("figures", "Figure_PanelA_Differential_Outgoing_Signaling.pdf"), width = panel_w, height = panel_h)
draw(
  ht_out,
  column_title = "Differential Outgoing Signaling: G-MDSC vs. Mature PMN",
  column_title_gp = gpar(fontface = "bold", fontsize = 12.5),
  padding = unit(c(6, 26, 18, 14), "mm")
)
dev.off()

png(file.path("figures", "Figure_PanelA_Differential_Outgoing_Signaling.png"), width = panel_w, height = panel_h, units = "in", res = 300)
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
pdf(file.path("figures", "Figure_PanelB_Differential_Incoming_Signaling.pdf"), width = panel_w, height = panel_h)
draw(
  ht_in,
  column_title = "Differential Incoming Signaling: G-MDSC vs. Mature PMN (Top 8)",
  column_title_gp = gpar(fontface = "bold", fontsize = 12.5),
  padding = unit(c(6, 26, 18, 14), "mm")
)
dev.off()

png(file.path("figures", "Figure_PanelB_Differential_Incoming_Signaling.png"), width = panel_w, height = panel_h, units = "in", res = 300)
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
ggsave(file.path("figures", "Figure_PanelA_Differential_Outgoing_Lollipop.pdf"), plot = p_out_lollipop, width = 10.5, height = 8.5)
ggsave(file.path("figures", "Figure_PanelA_Differential_Outgoing_Lollipop.png"), plot = p_out_lollipop, width = 10.5, height = 8.5, dpi = 300)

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
ggsave(file.path("figures", "Figure_PanelB_Differential_Incoming_Lollipop.pdf"), plot = p_in_lollipop, width = 10.5, height = 8.5)
ggsave(file.path("figures", "Figure_PanelB_Differential_Incoming_Lollipop.png"), plot = p_in_lollipop, width = 10.5, height = 8.5, dpi = 300)

cat("\n=======================================================\n")
cat("SUCCESSFULLY EXPORTED PAIRED DIFFERENTIAL LOLLIPOPS:\n")
cat(" 1. Figure_PanelA_Differential_Outgoing_Lollipop.pdf / .png\n")
cat(" 2. Figure_PanelB_Differential_Incoming_Lollipop.pdf / .png\n")
cat("=======================================================\n")

# Record R session and package versions for reproducibility
writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
