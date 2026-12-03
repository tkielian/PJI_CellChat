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