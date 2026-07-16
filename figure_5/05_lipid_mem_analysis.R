library(tidyverse)
library(edgeR)

source("src/plotting.R")
source("src/MEM_cluster_comparisons.R")

lipidomic_input <- "data/raw/lipidomics/Lipids_Normalized.csv"
annotation_input <- "data/raw/lipidomics/Lipidomics_Annotation_minimal.csv"
cluster_input <- "outputs/results/figure_2/MRE_clusters.csv"

figures_dir <- "outputs/figures/figure_5"
results_dir <- "outputs/results/figure_5"
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

read_indexed_csv <- function(path, id_col) {
  data <- read.csv(path, check.names = FALSE)
  rownames(data) <- data[[id_col]]
  data[[id_col]] <- NULL
  data
}

lipidomic_dta <- read_indexed_csv(lipidomic_input, "Unnamed: 0")
lipidomic_dta <- lipidomic_dta[rownames(lipidomic_dta) != "Total_protein (µg)", , drop = FALSE]
lipidomic_dta[] <- lapply(lipidomic_dta, as.numeric)
lipidomic_dta <- as.data.frame(t(as.matrix(lipidomic_dta)))
rownames(lipidomic_dta) <- gsub("\\.", "-", rownames(lipidomic_dta))
rownames(lipidomic_dta) <- gsub("_", "-", rownames(lipidomic_dta))
lipidomic_dta <- log(lipidomic_dta)
lipidomic_dta <- lipidomic_dta - min(lipidomic_dta, na.rm = TRUE)
lipidomic_dta <- t(lipidomic_dta)

lipidomic_anno <- read_indexed_csv(annotation_input, "Unnamed: 0")
lipidomic_anno <- lipidomic_anno %>%
  rownames_to_column("Sample") %>%
  mutate(
    Sample = gsub("_", "-", Sample),
    TumorType = factor(
      Tumortype,
      levels = c("GBM", "IDH_glioma"),
      labels = c("GBM", "Glioma")
    )
  )

mre_clusters <- read.csv(cluster_input, check.names = FALSE) %>%
  setNames(replace(colnames(.), 1, "row_id")) %>%
  dplyr::select(Sample, Patient.code, cluster_name)

lipidomic_anno <- lipidomic_anno %>%
  left_join(mre_clusters, by = "Sample") %>%
  column_to_rownames("Sample")

x <- DGEList(counts = lipidomic_dta, samples = lipidomic_anno)

lipid_d <- x$counts %>%
  reshape2::melt()
colnames(lipid_d) <- c("name", "Sample", "value")
lipid_d <- lipid_d %>%
  left_join(x$samples %>% rownames_to_column("Sample"), by = "Sample")
lipid_d$cluster_name <- factor(
  lipid_d$cluster_name,
  levels = c("Soft-Elastic", "Soft-Fluidic", "Stiff-Elastic")
)

lipid_d_mem <- lipid_d %>%
  dplyr::select(
    name,
    value,
    IDH.status = TumorType,
    Patient.Code = Patient.code,
    cluster_name
  ) %>%
  drop_na(cluster_name)

run_mem_analysis_with_sig_features <- function(data,
                                               cluster_levels,
                                               output_file,
                                               width,
                                               height,
                                               facet_ncol = 7,
                                               p_thresh = 0.1) {
  all_results <- analyze_cluster_comparisons_no_int(
    data = data,
    cluster_colors = palette_mre_profile,
    cluster_levels = cluster_levels,
    plot_ncol = 2,
    facet_ncol = facet_ncol,
    adjust_method = "tukey",
    show_ns = FALSE,
    verbose = FALSE
  )

  sig_features <- all_results$stats_within %>%
    filter(p.value < p_thresh) %>%
    distinct(name) %>%
    pull(name) %>%
    as.character()

  if (length(sig_features) == 0) {
    warning("No features passed p.value < ", p_thresh, " for ", output_file)
    return(list(all = all_results, filtered = NULL, sig_features = sig_features))
  }

  filtered_results <- analyze_cluster_comparisons_no_int(
    data = data %>% filter(name %in% sig_features),
    cluster_colors = palette_mre_profile,
    cluster_levels = cluster_levels,
    plot_ncol = 2,
    facet_ncol = facet_ncol,
    adjust_method = "tukey",
    show_ns = FALSE,
    verbose = FALSE
  )

  ggsave(
    file.path(figures_dir, output_file),
    filtered_results$plot,
    width = width,
    height = height,
    dpi = 700
  )

  list(all = all_results, filtered = filtered_results, sig_features = sig_features)
}

lipid_d_mem_gbm <- lipid_d_mem %>%
  filter(IDH.status == "GBM")
gbm_analysis <- run_mem_analysis_with_sig_features(
  data = lipid_d_mem_gbm,
  cluster_levels = c("Soft-Elastic", "Soft-Fluidic", "Stiff-Elastic"),
  output_file = "lipid_GBM_MEM.pdf",
  width = 6.5,
  height = 2.5,
  p_thresh = 0.1
)

lipid_d_mem_glioma <- lipid_d_mem %>%
  filter(IDH.status == "Glioma", cluster_name != "Soft-Fluidic")
glioma_analysis <- run_mem_analysis_with_sig_features(
  data = lipid_d_mem_glioma,
  cluster_levels = c("Soft-Elastic", "Stiff-Elastic"),
  output_file = "lipid_Glioma_MEM.pdf",
  width = 6.5,
  height = 2.5,
  facet_ncol = 9,
  p_thresh = 0.05
)

saveRDS(
  gbm_analysis$all$stats_within,
  file.path(results_dir, "lipid_GBM_MEM_stats_within.rds")
)
saveRDS(
  glioma_analysis$all$stats_within,
  file.path(results_dir, "lipid_Glioma_MEM_stats_within.rds")
)

cat("Wrote MEM plots to:", figures_dir, "\n")
cat("Wrote MEM statistics to:", results_dir, "\n")
cat("GBM significant lipids:", length(gbm_analysis$sig_features), "\n")
cat("Glioma significant lipids:", length(glioma_analysis$sig_features), "\n")
