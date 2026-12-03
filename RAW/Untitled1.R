library(dplyr)

# Define the base directory
base_dir <- "C:/Users/zachary.vanroy.UNMC_DOMAIN/OneDrive - University of Nebraska Medical Center/Zach's Lab Stuff (Migrated)/Experuments (Migrated)/X031 PJICranio scRNA-seq/Cell Annotation"

# Function to read, merge, pool, and calculate percentages for a given set of samples
process_pooled_samples <- function(samples) {
  merged_list <- list()
  
  for (sample in samples) {
    main_path <- file.path(base_dir, paste0(sample, "_main.csv"))
    fine_path <- file.path(base_dir, paste0(sample, "_fine.csv"))
    
    # Read and clean main labels
    df_main <- read.csv(main_path)
    df_main <- df_main[, c(1, ncol(df_main))]
    colnames(df_main) <- c("Barcode", "Main_Label")
    
    # Read and clean fine labels
    df_fine <- read.csv(fine_path)
    df_fine <- df_fine[, c(1, ncol(df_fine))]
    colnames(df_fine) <- c("Barcode", "Fine_Label")
    
    # Merge and store
    df_merged <- inner_join(df_main, df_fine, by = "Barcode")
    merged_list[[sample]] <- df_merged
  }
  
  # Combine all samples into one pooled dataframe
  pooled_df <- bind_rows(merged_list)
  
  # Calculate fine label percentages within each main label
  summary_table <- pooled_df %>%
    group_by(Main_Label, Fine_Label) %>%
    summarise(Count = n(), .groups = 'drop') %>%
    group_by(Main_Label) %>%
    mutate(Percentage = round((Count / sum(Count)) * 100, 2)) %>%
    arrange(Main_Label, desc(Percentage))
  
  return(summary_table)
}

# Define the sample groupings
blood_samples <- c("PJI1B", "PJI2B", "PJI5B")
tissue_samples <- c("PJI2T", "PJI5T")

# Generate the summary tables
blood_table <- process_pooled_samples(blood_samples)
tissue_table <- process_pooled_samples(tissue_samples)

# Print tables to the console
cat("\n--- POOLED BLOOD SAMPLES ---\n")
print(as.data.frame(blood_table), row.names = FALSE)

cat("\n--- POOLED TISSUE SAMPLES ---\n")
print(as.data.frame(tissue_table), row.names = FALSE)

# Save tables as CSV files for easy viewing in Excel
write.csv(blood_table, file.path(base_dir, "Pooled_Blood_Composition.csv"), row.names = FALSE)
write.csv(tissue_table, file.path(base_dir, "Pooled_Tissue_Composition.csv"), row.names = FALSE)

library(tidyverse)
library(Seurat)
library(scales)
library(patchwork)

# -----------------------------------------------------------------------------
# 1. PREPARE SUBTYPE BREAKDOWN FOR EACH MAIN CELL TYPE
# -----------------------------------------------------------------------------
main_lineages <- unique(pji_seurat@meta.data$labels)
main_lineages <- main_lineages[!is.na(main_lineages)]

plot_list <- list()

for (lineage in main_lineages) {
  
  # Filter cells for the specific main lineage
  df_sub <- pji_seurat@meta.data %>%
    filter(labels == lineage) %>%
    mutate(fine = ifelse(is.na(fine_labels), "Unassigned", fine_labels)) %>%
    # Use explicit group_by + summarise to avoid plyr::count namespace masking
    group_by(fine) %>%
    summarise(count = n(), .groups = "drop") %>%
    mutate(
      pct = (count / sum(count)) * 100,
      # Collapse subtypes < 1.5% into "Other"
      fine_collapsed = ifelse(pct < 1.5, "Other", fine)
    ) %>%
    group_by(fine_collapsed) %>%
    summarise(count = sum(count), pct = sum(pct), .groups = "drop") %>%
    arrange(desc(pct))
  
  # Ensure "Other" appears last in factor levels if present
  if ("Other" %in% df_sub$fine_collapsed) {
    ordered_levels <- c(setdiff(df_sub$fine_collapsed, "Other"), "Other")
  } else {
    ordered_levels <- df_sub$fine_collapsed
  }
  df_sub$fine_collapsed <- factor(df_sub$fine_collapsed, levels = ordered_levels)
  
  # Build clean legend labels with percentages
  df_sub <- df_sub %>%
    mutate(legend_label = paste0(gsub("_", " ", fine_collapsed), " (", round(pct, 1), "%)"))
  
  # ---------------------------------------------------------------------------
  # 2. GENERATE DONUT / PIE CHART
  # ---------------------------------------------------------------------------
  p <- ggplot(df_sub, aes(x = 2, y = pct, fill = fine_collapsed)) +
    geom_bar(stat = "identity", width = 1, color = "white", linewidth = 0.5) +
    coord_polar(theta = "y", start = 0) +
    xlim(0.5, 2.5) + # Donut format (use xlim(0, 2) if you want a solid pie)
    scale_fill_discrete(labels = df_sub$legend_label) +
    theme_void(base_size = 12) +
    labs(
      title = paste0(lineage, " Composition"),
      subtitle = paste0("Total cells: ", comma(sum(df_sub$count))),
      fill = "Fine Subtype"
    ) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray30", margin = margin(b = 8)),
      legend.position = "right",
      legend.text = element_text(size = 9),
      legend.title = element_text(face = "bold", size = 10)
    )
  
  # Save individual chart
  clean_name <- gsub("[^A-Za-z0-9]", "_", lineage)
  ggsave(paste0("Pie_Chart_", clean_name, ".png"), plot = p, width = 7, height = 4.5, dpi = 300, bg = "white")
  
  plot_list[[lineage]] <- p
}

# -----------------------------------------------------------------------------
# 3. COMBINE ALL 5 INTO A SINGLE MULTI-PANEL FIGURE
# -----------------------------------------------------------------------------
combined_pies <- wrap_plots(plot_list, ncol = 3)
ggsave("Figure_Supplemental_Fine_Subtypes_All_Lineages.png", 
       plot = combined_pies, width = 18, height = 10, dpi = 300, bg = "white")

print("Generated pie charts for all lineages successfully!")