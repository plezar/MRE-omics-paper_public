library(tidyverse)

source("src/plotting.R")
source("src/MEM_cluster_comparisons.R")

abnormality_input <- "outputs/results/figure_5/lipidomic_abnormality_spearman.csv"
annotation_input <- "data/raw/lipidomics/Lipidomics_Annotation_minimal.csv"
mre_input <- "data/raw/clinical/MRE_measurements_MRE_space.csv"
cluster_input <- "outputs/results/figure_2/MRE_clusters.csv"

results_dir <- "outputs/results/figure_5"
figures_dir <- "outputs/figures/figure_5"

merged_output <- file.path(results_dir, "lipidomic_abnormality_mre_associations.csv")
cluster_plot_output <- file.path(figures_dir, "lipidomic_abnormality_by_mre_cluster.pdf")

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

abnormality_df <- read.csv(abnormality_input, check.names = FALSE) %>%
  mutate(Sample = gsub("_", "-", Sample))

annotation_df <- read.csv(annotation_input, check.names = FALSE) %>%
  setNames(replace(colnames(.), 1, "Sample")) %>%
  mutate(
    Sample = gsub("_", "-", Sample),
    tumor_group = factor(
      Tumortype,
      levels = c("GBM", "IDH_glioma"),
      labels = c("IDHwt", "IDHmut")
    )
  ) %>%
  dplyr::select(Sample, Patient, tumor_group)

mre_df <- read.csv(mre_input, check.names = FALSE)
colnames(mre_df)[1] <- "Patient.code"
mre_df <- mre_df %>%
  mutate(
    Patient.code = as.character(Patient.code),
    Sample = paste0(Patient.code, "-", ROI)
  ) %>%
  dplyr::select(Sample, Stiffness, Viscosity)

cluster_df <- read.csv(cluster_input, check.names = FALSE) %>%
  setNames(replace(colnames(.), 1, "row_id")) %>%
  dplyr::select(Sample, cluster_name)

association_df <- abnormality_df %>%
  left_join(annotation_df, by = "Sample") %>%
  left_join(mre_df, by = "Sample") %>%
  left_join(cluster_df, by = "Sample")

write.csv(association_df, merged_output, row.names = FALSE, quote = FALSE)

abnormality_long <- association_df %>%
  pivot_longer(
    cols = c(
      "Cortical gray matter",
      "Allocortical / limbic gray matter",
      "Deep gray matter",
      "White matter"
    ),
    names_to = "reference_region",
    values_to = "lipidomic_abnormality"
  ) %>%
  mutate(
    reference_region = recode(
      reference_region,
      "Cortical gray matter" = "CGM",
      "Allocortical / limbic gray matter" = "ALGM",
      "Deep gray matter" = "DGM",
      "White matter" = "WM"
    )
  )

cluster_levels_to_plot <- c("Soft-Elastic", "Stiff-Elastic")

make_cluster_plot <- function(data, output_file) {
  cluster_plot_data <- data %>%
    filter(
      !is.na(tumor_group),
      !is.na(cluster_name),
      cluster_name %in% cluster_levels_to_plot
    ) %>%
    transmute(
      Patient.Code = Patient,
      IDH.status = tumor_group,
      cluster_name = factor(cluster_name, levels = cluster_levels_to_plot),
      name = reference_region,
      value = lipidomic_abnormality
    ) %>%
    drop_na()

  cluster_results <- analyze_2_cluster_comparisons(
    data = cluster_plot_data,
    cluster_colors = palette_mre_profile[cluster_levels_to_plot],
    cluster_levels = cluster_levels_to_plot,
    adjust_method = "tukey",
    show_ns = FALSE,
    verbose = FALSE,
    y_scale = "fixed"
  )

  p_cluster <- cluster_results$plot +
    labs(
      x = "MRE cluster",
      y = "Lipidomic abnormality\n1 - Spearman R"
    )

  ggsave(output_file, p_cluster, width = 4.5, height = 4.5, dpi = 700)
}

make_cluster_plot(abnormality_long, cluster_plot_output)

cat("Wrote merged table:", merged_output, "\n")
cat("Wrote boxplots:", cluster_plot_output, "\n")
