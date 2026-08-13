library(arrow)
library(cowplot)
library(dplyr)
library(ggplot2)
library(purrr)
library(readr)
library(scales)
library(tidyr)
library(yaml)

repo_root <- getwd()
if (!dir.exists(file.path(repo_root, "src"))) {
  repo_root <- dirname(repo_root)
}

source(file.path(repo_root, "src", "plotting.R"))

voxel_parquet_path <- file.path(
  repo_root,
  "data",
  "intermediate",
  "figure_1",
  "normalized_voxels_tumor.parquet"
)
patient_metadata_path <- file.path(repo_root, "data", "raw", "clinical", "patient_metadata.csv")
labels_path <- file.path(repo_root, "src", "labels.yaml")
figure_dir <- file.path(repo_root, "outputs", "figures", "figure_1")
result_dir <- file.path(repo_root, "outputs", "results", "figure_1")

dir.create(figure_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(result_dir, showWarnings = FALSE, recursive = TRUE)

labels <- yaml::read_yaml(labels_path)
region_levels <- label_names("segmentation")

feature_levels <- c("Stiffness", "Fluidity", "Joint MRE")
feature_palette <- c(
  Stiffness = palette_stiff_soft[["Stiff"]],
  Fluidity = palette_elastic_fluidic[["Fluidic"]],
  `Joint MRE` = "#4D4D4D"
)

bootstrap_replicates <- 2000L
bootstrap_seed <- 20260813L
majority_boundary <- 0.5

patient_metadata <- readr::read_csv(patient_metadata_path, show_col_types = FALSE) %>%
  rename(IDH.status = `IDH status`) %>%
  mutate(patient_id = as.character(PatientCode)) %>%
  select(patient_id, IDH.status)

voxel_df <- read_parquet(
  voxel_parquet_path,
  col_select = c("patient", "seq", "i", "j", "k", "region", "value")
) %>%
  as_tibble() %>%
  mutate(
    patient_id = as.character(patient),
    seq = as.character(seq),
    region = as.character(region),
    value = as.numeric(value),
    feature = case_when(
      seq == "MRE_Gabs_wmnorm_mean" ~ "Gabs",
      seq == "MRE_Y_wmnorm_mean" ~ "Y",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(feature)) %>%
  select(patient_id, i, j, k, region, feature, value) %>%
  pivot_wider(names_from = feature, values_from = value) %>%
  left_join(patient_metadata, by = "patient_id") %>%
  filter(
    IDH.status == "IDHwt",
    is.finite(Gabs),
    is.finite(Y),
    Gabs > 0,
    Y > 0,
    !is.na(region)
  ) %>%
  mutate(
    region = factor(region, levels = region_levels),
    Gabs = log(Gabs + 1) - log(2),
    Y = log(Y + 1) - log(2)
  ) %>%
  filter(!is.na(region))

if (nrow(voxel_df) == 0) {
  stop("No IDH-WT voxels with valid Gabs, Y, and anatomical region values were found.")
}

patient_mean_df <- voxel_df %>%
  group_by(patient_id) %>%
  summarise(
    n_voxels = n(),
    Gabs_patient_mean = mean(Gabs),
    Y_patient_mean = mean(Y),
    .groups = "drop"
  )

within_feature_scale <- voxel_df %>%
  left_join(
    patient_mean_df %>% select(patient_id, Gabs_patient_mean, Y_patient_mean),
    by = "patient_id"
  ) %>%
  summarise(
    n_voxels = n(),
    n_patients = n_distinct(patient_id),
    Gabs_within_ss = sum((Gabs - Gabs_patient_mean)^2),
    Y_within_ss = sum((Y - Y_patient_mean)^2),
    .groups = "drop"
  ) %>%
  mutate(
    Gabs_within_sd = sqrt(Gabs_within_ss / (n_voxels - n_patients)),
    Y_within_sd = sqrt(Y_within_ss / (n_voxels - n_patients))
  )

if (any(!is.finite(c(within_feature_scale$Gabs_within_sd, within_feature_scale$Y_within_sd)))) {
  stop("Within-patient feature scaling failed because a feature has zero or non-finite variance.")
}

voxel_df <- voxel_df %>%
  mutate(
    Gabs_z = Gabs / within_feature_scale$Gabs_within_sd,
    Y_z = Y / within_feature_scale$Y_within_sd
  )

patient_mean_df <- voxel_df %>%
  group_by(patient_id) %>%
  summarise(
    n_voxels = n(),
    Gabs_patient_mean = mean(Gabs),
    Y_patient_mean = mean(Y),
    Gabs_z_patient_mean = mean(Gabs_z),
    Y_z_patient_mean = mean(Y_z),
    .groups = "drop"
  )

patient_region_df <- voxel_df %>%
  group_by(patient_id, region) %>%
  summarise(
    n_region_voxels = n(),
    Gabs_region_mean = mean(Gabs),
    Y_region_mean = mean(Y),
    Gabs_z_region_mean = mean(Gabs_z),
    Y_z_region_mean = mean(Y_z),
    .groups = "drop"
  ) %>%
  left_join(patient_mean_df, by = "patient_id")

patient_total_df <- voxel_df %>%
  group_by(patient_id) %>%
  summarise(
    ss_total_Gabs = sum((Gabs - mean(Gabs))^2),
    ss_total_Y = sum((Y - mean(Y))^2),
    ss_total_joint = sum(
      (Gabs_z - mean(Gabs_z))^2 +
        (Y_z - mean(Y_z))^2
    ),
    .groups = "drop"
  )

patient_variance_df <- patient_region_df %>%
  group_by(patient_id) %>%
  summarise(
    n_regions = n_distinct(region),
    n_voxels = first(n_voxels),
    ss_region_Gabs = sum(n_region_voxels * (Gabs_region_mean - Gabs_patient_mean)^2),
    ss_region_Y = sum(n_region_voxels * (Y_region_mean - Y_patient_mean)^2),
    ss_region_joint = sum(
      n_region_voxels * (
        (Gabs_z_region_mean - Gabs_z_patient_mean)^2 +
        (Y_z_region_mean - Y_z_patient_mean)^2
      )
    ),
    .groups = "drop"
  ) %>%
  left_join(patient_total_df, by = "patient_id")

# The variance fractions are defined within patient, so patient-level variation
# is not counted as anatomical variation. The joint fraction uses equalized
# within-patient scales for Gabs and Y.
patient_variance_df <- patient_variance_df %>%
  mutate(
    r2_Gabs = ifelse(ss_total_Gabs > 0, ss_region_Gabs / ss_total_Gabs, NA_real_),
    r2_Y = ifelse(ss_total_Y > 0, ss_region_Y / ss_total_Y, NA_real_),
    r2_joint = ifelse(ss_total_joint > 0, ss_region_joint / ss_total_joint, NA_real_)
  ) %>%
  filter(
    is.finite(r2_Gabs),
    is.finite(r2_Y),
    is.finite(r2_joint)
  )

if (nrow(patient_variance_df) < 2) {
  stop("At least two IDH-WT patients with non-zero within-patient variance are required.")
}

observed_variance <- tibble(
  feature = feature_levels,
  ss_region = c(
    sum(patient_variance_df$ss_region_Gabs),
    sum(patient_variance_df$ss_region_Y),
    sum(patient_variance_df$ss_region_joint)
  ),
  ss_total = c(
    sum(patient_variance_df$ss_total_Gabs),
    sum(patient_variance_df$ss_total_Y),
    sum(patient_variance_df$ss_total_joint)
  ),
  pooled_r2 = ss_region / ss_total,
  patient_mean_r2 = c(
    mean(patient_variance_df$r2_Gabs),
    mean(patient_variance_df$r2_Y),
    mean(patient_variance_df$r2_joint)
  ),
  n_patients = nrow(patient_variance_df),
  n_voxels = sum(patient_variance_df$n_voxels)
)

set.seed(bootstrap_seed)
patient_ids <- patient_variance_df$patient_id

bootstrap_variance <- map_dfr(seq_len(bootstrap_replicates), function(iteration) {
  sampled_ids <- sample(patient_ids, size = length(patient_ids), replace = TRUE)
  sampled_df <- patient_variance_df[match(sampled_ids, patient_variance_df$patient_id), ]

  tibble(
    iteration = iteration,
    Gabs_pooled_r2 = sum(sampled_df$ss_region_Gabs) / sum(sampled_df$ss_total_Gabs),
    Y_pooled_r2 = sum(sampled_df$ss_region_Y) / sum(sampled_df$ss_total_Y),
    `Joint MRE_pooled_r2` = sum(sampled_df$ss_region_joint) / sum(sampled_df$ss_total_joint),
    Gabs_patient_mean_r2 = mean(sampled_df$r2_Gabs),
    Y_patient_mean_r2 = mean(sampled_df$r2_Y),
    `Joint MRE_patient_mean_r2` = mean(sampled_df$r2_joint)
  )
})

summarize_bootstrap <- function(feature, estimand, estimate, values, n_patients, n_voxels) {
  ci <- quantile(values, probs = c(0.025, 0.975), na.rm = TRUE, names = FALSE)

  tibble(
    feature = feature,
    estimand = estimand,
    estimate = estimate,
    lower_95_ci = ci[[1]],
    upper_95_ci = ci[[2]],
    bootstrap_probability_above_50_percent = mean(values > majority_boundary),
    n_patients = n_patients,
    n_voxels = n_voxels
  )
}

variance_results <- bind_rows(
  summarize_bootstrap(
    "Stiffness", "Pooled within-patient variance", observed_variance$pooled_r2[[1]],
    bootstrap_variance$Gabs_pooled_r2, nrow(patient_variance_df), sum(patient_variance_df$n_voxels)
  ),
  summarize_bootstrap(
    "Fluidity", "Pooled within-patient variance", observed_variance$pooled_r2[[2]],
    bootstrap_variance$Y_pooled_r2, nrow(patient_variance_df), sum(patient_variance_df$n_voxels)
  ),
  summarize_bootstrap(
    "Joint MRE", "Pooled within-patient variance", observed_variance$pooled_r2[[3]],
    bootstrap_variance$`Joint MRE_pooled_r2`, nrow(patient_variance_df), sum(patient_variance_df$n_voxels)
  ),
  summarize_bootstrap(
    "Stiffness", "Equal-patient mean", observed_variance$patient_mean_r2[[1]],
    bootstrap_variance$Gabs_patient_mean_r2, nrow(patient_variance_df), sum(patient_variance_df$n_voxels)
  ),
  summarize_bootstrap(
    "Fluidity", "Equal-patient mean", observed_variance$patient_mean_r2[[2]],
    bootstrap_variance$Y_patient_mean_r2, nrow(patient_variance_df), sum(patient_variance_df$n_voxels)
  ),
  summarize_bootstrap(
    "Joint MRE", "Equal-patient mean", observed_variance$patient_mean_r2[[3]],
    bootstrap_variance$`Joint MRE_patient_mean_r2`, nrow(patient_variance_df), sum(patient_variance_df$n_voxels)
  )
) %>%
  mutate(
    majority_boundary = majority_boundary,
    majority_minority_conclusion = case_when(
      lower_95_ci > majority_boundary ~ "Majority supported",
      upper_95_ci < majority_boundary ~ "Minority supported",
      TRUE ~ "Not resolved at 95% CI"
    ),
    feature = factor(feature, levels = feature_levels),
    estimand = factor(
      estimand,
      levels = c("Equal-patient mean", "Pooled within-patient variance")
    )
  )

patient_variance_long <- patient_variance_df %>%
  select(patient_id, r2_Gabs, r2_Y, r2_joint) %>%
  pivot_longer(
    cols = starts_with("r2_"),
    names_to = "feature",
    values_to = "r2"
  ) %>%
  mutate(
    feature = recode(
      feature,
      r2_Gabs = "Stiffness",
      r2_Y = "Fluidity",
      r2_joint = "Joint MRE"
    ),
    feature = factor(feature, levels = feature_levels)
  )

variance_plot_data <- variance_results %>%
  filter(estimand == "Equal-patient mean") %>%
  mutate(feature = factor(feature, levels = feature_levels))

p_variance <- ggplot(variance_plot_data, aes(x = feature, y = estimate, color = feature)) +
  geom_hline(
    yintercept = majority_boundary,
    linetype = "dashed",
    linewidth = 0.5,
    color = "grey35"
  ) +
  geom_point(
    data = patient_variance_long,
    aes(x = feature, y = r2, color = feature),
    inherit.aes = FALSE,
    shape = 21,
    alpha = 0.4,
    size = 1,
    position = position_jitter(width = 0.08, height = 0, seed = bootstrap_seed)
  ) +
  geom_errorbar(
    aes(ymin = lower_95_ci, ymax = upper_95_ci),
    width = 0.2,
    linewidth = 0.6
  ) +
  geom_point(
    size = 3
  ) +
  scale_x_discrete(drop = FALSE, labels = feature_levels) +
  scale_y_continuous(
    limits = c(0, 0.55),
    breaks = seq(0, 0.5, by = 0.1),
    labels = scales::label_percent(accuracy = 1),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_color_manual(values = feature_palette, guide = "none") +
  theme_paper(14) +
  theme(plot.margin = margin(5.5, 5.5, 5.5, 22)) +
  labs(
    x = "MRE feature",
    y = "Variance %"
  )

write_csv(
  observed_variance,
  file.path(result_dir, "anatomical_variance_partition_observed.csv")
)
write_csv(
  variance_results %>% mutate(across(where(is.factor), as.character)),
  file.path(result_dir, "anatomical_variance_partition_bootstrap_summary.csv")
)
write_csv(
  patient_variance_df,
  file.path(result_dir, "anatomical_variance_partition_patient.csv")
)
write_csv(
  within_feature_scale,
  file.path(result_dir, "anatomical_variance_feature_scaling.csv")
)
write_csv(
  tibble(
    IDH.status = "IDHwt",
    n_patients = nrow(patient_variance_df),
    n_voxels = sum(patient_variance_df$n_voxels),
    bootstrap_replicates = bootstrap_replicates,
    bootstrap_seed = bootstrap_seed,
    majority_boundary = majority_boundary,
    transform = "log(feature + 1) - log(2); joint features scaled by pooled within-patient SD"
  ),
  file.path(result_dir, "anatomical_variance_analysis_diagnostics.csv")
)

ggsave(
  filename = file.path(figure_dir, "MRE_anatomical_variance_partition.pdf"),
  plot = p_variance,
  width = 4.2,
  height = 2.2
)
