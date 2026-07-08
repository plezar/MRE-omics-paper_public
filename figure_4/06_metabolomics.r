#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(emmeans)
  library(lmerTest)
})

repo_root <- getwd()
if (!dir.exists(file.path(repo_root, "src"))) {
  repo_root <- dirname(repo_root)
}

source(file.path(repo_root, "src", "plotting.R"))
source(file.path(repo_root, "src", "MEM_cluster_comparisons.R"))

metabolite_path <- file.path(repo_root, "data", "raw", "metabolomics", "Metabolites_norm.csv")
annotation_path <- file.path(repo_root, "data", "raw", "metabolomics", "metab_anno_minimal.csv")
clusters_path <- file.path(repo_root, "outputs", "results", "figure_2", "MRE_clusters.csv")
figure_dir <- file.path(repo_root, "outputs", "figures", "figure_4", "metabolomics")
results_dir <- file.path(repo_root, "outputs", "results", "figure_4", "metabolomics")

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

metab_dta <- read.csv(metabolite_path)
metab_dta$Sample <- paste(metab_dta$Patient_num, metab_dta$Sample_num, sep = "-")
rownames(metab_dta) <- metab_dta$Sample
metab_dta$Patient_num <- NULL
metab_dta$TumorType <- NULL
metab_dta$Sample_num <- NULL
metab_dta$Sample <- NULL

metab_anno <- read.csv(annotation_path, row.names = 1) %>%
  rownames_to_column("Sample")

mre_clusters <- read.csv(clusters_path, row.names = 1)

metab_anno <- metab_anno %>%
  left_join(mre_clusters %>% dplyr::select(Sample, cluster_name), by = "Sample")

metab_dta <- metab_dta[!is.na(metab_anno$cluster_name), ]
metab_dta <- log10(metab_dta)
metab_anno <- metab_anno[!is.na(metab_anno$cluster_name), ]

sample_counts <- table(metab_anno$Patient.code)
sample_summary <- data.frame(
  metric = c("mean_samples_per_patient", "sd_samples_per_patient"),
  value = c(mean(sample_counts), sd(sample_counts))
)
write.csv(sample_summary, file.path(results_dir, "metabolomics_sample_summary.csv"), row.names = FALSE)

metab_dta_long <- metab_dta %>%
  rownames_to_column("Sample") %>%
  pivot_longer(!Sample) %>%
  left_join(metab_anno, by = "Sample")

metab_dta_long$cluster_name <- factor(
  metab_dta_long$cluster_name,
  levels = c("Soft-Elastic", "Soft-Fluidic", "Stiff-Elastic")
)
metab_dta_long$name <- factor(metab_dta_long$name)
levels(metab_dta_long$name) <- c("Ace", "Ala", "Cr", "GPC", "Gly", "Lac", "m-Ins")

metab_dta_glmm <- metab_dta_long %>%
  dplyr::select(name, value, Patient.Code = Patient.code, IDH.status = IDH.tatus, cluster_name) %>%
  drop_na(IDH.status, cluster_name)

run_mem_metab_analysis <- function(data, idh_status, output_file, width = 7.5, height = 2.75) {
  data_subset <- data %>% filter(IDH.status == idh_status)

  analyze_results <- analyze_cluster_comparisons_no_int(
    data = data_subset,
    cluster_colors = palette_mre_profile,
    cluster_levels = c("Soft-Elastic", "Soft-Fluidic", "Stiff-Elastic"),
    plot_ncol = 2,
    adjust_method = "tukey",
    show_ns = FALSE,
    verbose = TRUE
  )

  ggsave(
    analyze_results$plot,
    path = figure_dir,
    filename = output_file,
    width = width,
    height = height,
    dpi = 700
  )

  analyze_results
}

results_gbm_idhwt <- run_mem_metab_analysis(
  data = metab_dta_glmm,
  idh_status = "wild-type",
  output_file = "metab_MEM_IDHwt.pdf"
)

results_gbm_idhmut <- run_mem_metab_analysis(
  data = metab_dta_glmm,
  idh_status = "mutant",
  output_file = "metab_MEM_IDHmut.pdf"
)

saveRDS(
  list(
    IDHwt = results_gbm_idhwt,
    IDHmut = results_gbm_idhmut
  ),
  file.path(results_dir, "metabolomics_mem_results.rds")
)
