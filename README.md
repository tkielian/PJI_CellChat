# NOTE: All scripts used for analysis in this manuscript are included in the folder RAW. For ease of interpretation, these scripts are also presented in an organized format, utilizing an LLM to enhance clarity and merge related files and analyses.

# Below, you will find a structured overview of the LLM organized repository. See "RAW" folder for original files.

# Periprosthetic Joint Infection (PJI) Synovial vs. Peripheral Blood scRNA-seq Analysis

Reproducible R analysis pipeline generating all data-driven figures and tables for the manuscript. All statistical models, random seeds (`set.seed(42)`), UMI equalization steps, and plotting functions are preserved verbatim from the original analysis scripts.

## Repository Structure

```text
PJI-Synovial-scRNAseq/
├── README.md
├── .gitignore
├── data/
│   └── README_data.md                     # Input file naming & placement instructions
├── intermediates/                         # Generated .rds checkpoints (git-ignored)
├── scripts/
│   ├── 01_qc_harmony_and_global_de.R      # Fig. 1, Fig. 2A-D, Supp. Fig. 2, Supp. Fig. 3A-B, Supp. Fig. 4
│   ├── 02_lineage_pseudobulk_go.R         # Fig. 4B, Supp. Fig. 5, Supp. Fig. 6
│   ├── 03_global_cellchat_blood_tissue.R  # Fig. 3A-C, Fig. 4A, Supp. Fig. 7 & Reviewer 2 sensitivity
│   ├── 04_pmn_cca_gmdsc_trajectory.R      # Supp. Fig. 8A-E (CCA clustering, G-MDSC score, Slingshot)
│   └── 05_synovial_gmdsc_cellchat.R       # Fig. 5A-B, Supp. Fig. 9, Supp. Fig. 10
├── figures/                               # Rendered PNG/SVG/PDF figure panels
└── tables/                                # Differential expression, GO enrichment & CellChat CSVs
```

## Execution Order

Run all scripts sequentially from the repository root directory:

```bash
Rscript scripts/01_qc_harmony_and_global_de.R
Rscript scripts/02_lineage_pseudobulk_go.R
Rscript scripts/03_global_cellchat_blood_tissue.R
Rscript scripts/04_pmn_cca_gmdsc_trajectory.R
Rscript scripts/05_synovial_gmdsc_cellchat.R
```

## Figure-to-Script Mapping

| Manuscript Figure | Output File(s) in `figures/` | Generating Script |
| :--- | :--- | :--- |
| **Figure 1** | `Figure_1D_Balanced_Pathway_Heatmap.png` | `01_qc_harmony_and_global_de.R` |
| **Figure 2A–D** | `Figure_2A_Cellular_Landscape.png`, `Figure_2B_Compartment.png`, `Figure_2C_Patient_Origin.png`, `Figure_2D_Cell_Composition_BarPlot.png` | `01_qc_harmony_and_global_de.R` |
| **Figure 3A–C** | `Figure_Global_Interactions_Count_Weight_Polished.png`, `Figure_3_Differential_Heatmap_Clean_FullNames.png`, `Figure_3_DifferentialCount_Heatmap_Clean_FullNames.png`, `Figure_4_Top_Signaling_Pathways_RankNet.png`, `Figure_Signaling_Role_Vectors_Vertical_Optimized.png` | `03_global_cellchat_blood_tissue.R` |
| **Figure 4A** | `Figure_6_Pathway_Blocks_RightLabels.png` | `03_global_cellchat_blood_tissue.R` |
| **Figure 4B** | `Figure_CD4_Matched_Pseudobulk_Volcano.png`, `Figure_CD8_Matched_Pseudobulk_Volcano.png` | `02_lineage_pseudobulk_go.R` |
| **Figure 5A–B** | `Figure_PanelA_Differential_Outgoing_Signaling.png`, `Figure_PanelB_Differential_Incoming_Signaling.png` | `05_synovial_gmdsc_cellchat.R` |
| **Supp. Figure 2** | `Figure_1A_PCA_Final.png` | `01_qc_harmony_and_global_de.R` |
| **Supp. Figure 3A–B** | `Figure_1B_Volcano_Plot_Labeled.png`, `Figure_1C_Pathway_Enrichment_Solid.png` | `01_qc_harmony_and_global_de.R` |
| **Supp. Figure 4** | `Figure_Supplemental_Fine_Subtypes_All_Lineages.png` (`Pie_Chart_*.png`) | `01_qc_harmony_and_global_de.R` |
| **Supp. Figure 5** | `Figure_Pseudobulk_DESeq2_2x2_Grid_Top20_MonocytesFirst.png` | `02_lineage_pseudobulk_go.R` |
| **Supp. Figure 6** | `Figure_Pathway_Enrichment_Upregulated_2x2_Grid.png` | `02_lineage_pseudobulk_go.R` |
| **Supp. Figure 7** | `Figure_Signaling_Dynamics_Grid.png` | `03_global_cellchat_blood_tissue.R` |
| **Supp. Figure 8A–E** | `Figure_Master_PMN_CCA_Overlays.png`, `Figure_Master_GMDSC_Violin_Stats_Publication.png` | `04_pmn_cca_gmdsc_trajectory.R` |
| **Supp. Figure 9** | `Figure_PanelA_Differential_Outgoing_Lollipop.png` | `05_synovial_gmdsc_cellchat.R` |
| **Supp. Figure 10** | `Figure_PanelB_Differential_Incoming_Lollipop.png` | `05_synovial_gmdsc_cellchat.R` |

## Required R Packages

* **Single-Cell & Integration:** `Seurat` (v5), `harmony`, `SingleCellExperiment`, `slingshot`, `Matrix`
* **Differential Expression & Enrichment:** `DESeq2`, `clusterProfiler`, `org.Hs.eg.db`
* **Cell-Cell Communication:** `CellChat` (v2), `igraph`
* **Visualization & Data Wrangling:** `ggplot2`, `ggrepel`, `patchwork`, `cowplot`, `ComplexHeatmap`, `circlize`, `ggh4x`, `viridis`, `ggsignif`, `scales`, `dplyr`, `tidyr`, `tibble`, `stringr`, `tidyverse`
