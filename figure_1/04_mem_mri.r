library(arrow)
library(cowplot)
library(dplyr)
library(emmeans)
library(ggplot2)
library(ggpubr)
library(glmmTMB)
library(lme4)
library(purrr)
library(readr)
library(scales)
library(stringr)
library(tibble)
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

profile_levels <- label_names("profile")
profile_colors <- label_palette("profile")[profile_levels]

normalize_patient_id <- function(x) {
  gsub("\\.", "-", as.character(x))
}

identify_outliers_iqr <- function(x, group = NULL) {
  if (is.null(group)) {
    q1 <- quantile(x, 0.25, na.rm = TRUE)
    q3 <- quantile(x, 0.75, na.rm = TRUE)
    iqr <- q3 - q1
    return(which(x < (q1 - 1.5 * iqr) | x > (q3 + 1.5 * iqr)))
  }

  tibble(value = x, group = group, idx = seq_along(x)) %>%
    drop_na(value, group) %>%
    group_by(group) %>%
    mutate(
      q1 = quantile(value, 0.25, na.rm = TRUE),
      q3 = quantile(value, 0.75, na.rm = TRUE),
      iqr = q3 - q1,
      is_outlier = value < (q1 - 1.5 * iqr) | value > (q3 + 1.5 * iqr)
    ) %>%
    ungroup() %>%
    filter(is_outlier) %>%
    pull(idx) %>%
    sort()
}

canonicalize_seq <- function(seq) {
  case_when(
    seq == "ADC" ~ "ADC",
    seq == "FA" ~ "FA",
    seq == "MRE_Gabs_wmnorm_mean" ~ "Gabs",
    seq == "MRE_Y_wmnorm_mean" ~ "Y",
    seq == "CBV_wmnorm_mean" ~ "CBV",
    seq == "MTT" ~ "MTT",
    seq == "K2_wmnorm_mean" ~ "K2",
    seq == "VAI_vessel_size_image" ~ "VSI",
    TRUE ~ NA_character_
  )
}

fit_mre_profile_model <- function(mri_data, outcome_name) {
  model_rds <- file.path(result_dir, paste0("tumor_voxels_", outcome_name, "_mre_profile_model.rds"))

  if (file.exists(model_rds)) {
    return(readRDS(model_rds))
  }

  profile_df <- mri_data %>%
    select(patient_id, IDH.status, mre_profile, value = all_of(outcome_name)) %>%
    drop_na(patient_id, IDH.status, mre_profile, value) %>%
    mutate(
      mre_profile_group = case_when(
        mre_profile == 1 ~ "Soft-Elastic",
        mre_profile == 2 ~ "Soft-Fluidic",
        mre_profile == 3 ~ "Stiff-Elastic",
        mre_profile == 4 ~ "Stiff-Fluidic",
        TRUE ~ NA_character_
      ),
      mre_profile_group = factor(mre_profile_group, levels = profile_levels)
    ) %>%
    drop_na(mre_profile_group)

  model <- glmmTMB(
    value ~ mre_profile_group * IDH.status + (mre_profile_group | patient_id),
    ziformula = ~0,
    family = gaussian(link = "identity"),
    data = profile_df
  )

  newdat <- profile_df %>%
    distinct(patient_id, mre_profile_group, IDH.status)

  newdat$pred_mean <- predict(
    model,
    newdata = newdat,
    type = "response",
    re.form = NULL
  )

  result <- list(
    model = model,
    predicted_data = newdat %>%
      transmute(
        Patient.Code = patient_id,
        cluster_name = factor(mre_profile_group, levels = profile_levels),
        IDH.status = IDH.status,
        value = pred_mean,
        name = outcome_name
      ),
    observed_profile_levels = profile_df %>%
      count(mre_profile_group, sort = FALSE) %>%
      filter(n > 0) %>%
      pull(mre_profile_group) %>%
      as.character()
  )

  saveRDS(result, model_rds)
  result
}

assign_non_overlapping_levels <- function(x_start, x_end) {
  ord <- order(x_start, x_end, na.last = TRUE)
  levels <- integer(length(x_start))
  lane_last_end <- numeric(0)

  for (i in ord) {
    placed <- FALSE
    for (lane in seq_along(lane_last_end)) {
      if (x_start[i] > lane_last_end[lane]) {
        levels[i] <- lane
        lane_last_end[lane] <- x_end[i]
        placed <- TRUE
        break
      }
    }
    if (!placed) {
      lane_last_end <- c(lane_last_end, x_end[i])
      levels[i] <- length(lane_last_end)
    }
  }

  levels
}

build_stat_test_positions <- function(stats_data, data_summarised, idh_status_filter, show_ns = FALSE) {
  if (nrow(stats_data) == 0) {
    return(tibble())
  }

  cluster_levels <- levels(data_summarised$cluster_name)

  stats_data %>%
    mutate(
      .y. = "value",
      p = p.value,
      p.adj = p.value,
      p.signif = signif,
      p.adj.signif = signif
    ) %>%
    select(IDH.status, name, .y., group1, group2, p, p.adj, p.signif, p.adj.signif) %>%
    left_join(
      data_summarised %>%
        filter(IDH.status == idh_status_filter) %>%
        group_by(name) %>%
        summarise(
          max_errorbar = max(Mean + SE, na.rm = TRUE),
          min_errorbar = min(Mean - SE, na.rm = TRUE),
          data_range = max_errorbar - min_errorbar,
          .groups = "drop"
        ),
      by = "name"
    ) %>%
    group_by(name) %>%
    group_modify(~ {
      df <- .x %>%
        mutate(
          display_bracket = show_ns | p.signif != "ns",
          x1 = match(as.character(group1), cluster_levels),
          x2 = match(as.character(group2), cluster_levels),
          x_start = pmin(x1, x2),
          x_end = pmax(x1, x2),
          panel_range = if_else(
            is.finite(data_range) & data_range > 0,
            data_range,
            pmax(abs(max_errorbar), abs(min_errorbar), 1, na.rm = TRUE)
          )
        )

      display_idx <- which(df$display_bracket & is.finite(df$x_start) & is.finite(df$x_end))
      df$level <- 1L
      if (length(display_idx) > 0) {
        df$level[display_idx] <- assign_non_overlapping_levels(
          x_start = df$x_start[display_idx],
          x_end = df$x_end[display_idx]
        )
      }

      df %>%
        mutate(
          base_offset = pmax(0.6 * panel_range, 0.02),
          step = pmax(0.6 * panel_range, 0.02),
          y.position = max_errorbar + base_offset + step * pmax(level - 1, 0)
        )
    }) %>%
    ungroup() %>%
    select(
      -max_errorbar, -min_errorbar, -data_range, -display_bracket,
      -x1, -x2, -x_start, -x_end, -panel_range, -base_offset, -step
    )
}

compute_facet_y_range <- function(data_summarised, stat_test_data, show_ns = FALSE) {
  y_base <- data_summarised %>%
    group_by(IDH.status, name) %>%
    summarise(
      min_val = min(Mean - SE, na.rm = TRUE),
      max_val = max(Mean + SE, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      panel_range = max_val - min_val,
      panel_range = if_else(
        is.finite(panel_range) & panel_range > 0,
        panel_range,
        pmax(abs(max_val), 1, na.rm = TRUE)
      )
    )

  bracket_stats <- stat_test_data %>%
    mutate(display_bracket = show_ns | p.signif != "ns") %>%
    filter(display_bracket, is.finite(y.position)) %>%
    group_by(IDH.status, name) %>%
    summarise(
      bracket_top = max(y.position, na.rm = TRUE),
      max_level = max(level, na.rm = TRUE),
      .groups = "drop"
    )

  y_base %>%
    left_join(bracket_stats, by = c("IDH.status", "name")) %>%
    mutate(
      y_min = min_val - pmax(0.08 * panel_range, 0.02),
      y_max_data = max_val + pmax(0.18 * panel_range, 0.05),
      top_buffer = pmax((0.1 + 0.1 * coalesce(max_level, 1)) * panel_range, 0.015),
      y_max = if_else(
        is.na(bracket_top),
        y_max_data,
        pmax(y_max_data, bracket_top + top_buffer)
      )
    ) %>%
    select(IDH.status, name, y_min, y_max)
}

analyze_mre_profile_comparisons <- function(data, show_ns = FALSE) {
  data$cluster_name <- factor(as.character(data$cluster_name), levels = profile_levels)

  data_summarised <- data %>%
    group_by(name, IDH.status, cluster_name) %>%
    summarise(
      Mean = mean(value, na.rm = TRUE),
      SE = sd(value, na.rm = TRUE) / sqrt(n()),
      .groups = "drop"
    )

  lm_stat_all <- data %>%
    group_by(name) %>%
    nest() %>%
    mutate(
      model = map(data, ~ lmer(value ~ cluster_name * IDH.status + (1 | Patient.Code), data = .x)),
      emms_within_idh = map(model, ~ emmeans(.x, ~ cluster_name | IDH.status)),
      contrasts_within = map(emms_within_idh, ~ as.data.frame(pairs(.x, adjust = "tukey")))
    ) %>%
    select(name, contrasts_within)

  lm_stat_within <- lm_stat_all %>%
    unnest(cols = c(contrasts_within)) %>%
    mutate(
      contrast = as.character(contrast),
      group1 = sub(" - .*", "", contrast),
      group2 = sub(".* - ", "", contrast),
      group1 = gsub("cluster_name|\\(|\\)", "", group1),
      group2 = gsub("cluster_name|\\(|\\)", "", group2),
      IDH.status = gsub("cluster_name|\\s+", "", IDH.status),
      signif = case_when(
        p.value < 0.001 ~ "***",
        p.value < 0.01 ~ "**",
        p.value < 0.05 ~ "*",
        p.value < 0.1 ~ as.character(round(p.value, 3)),
        TRUE ~ "ns"
      )
    ) %>%
    arrange(p.value)

  stat_test_data <- bind_rows(lapply(unique(data$IDH.status), function(idh_status) {
    build_stat_test_positions(
      stats_data = lm_stat_within %>% filter(IDH.status == idh_status),
      data_summarised = data_summarised,
      idh_status_filter = idh_status,
      show_ns = show_ns
    )
  }))

  y_range <- compute_facet_y_range(
    data_summarised = data_summarised,
    stat_test_data = stat_test_data,
    show_ns = show_ns
  )

  plot <- ggplot(data_summarised, aes(x = cluster_name, y = Mean, color = cluster_name)) +
    geom_line(
      data = data %>%
        group_by(Patient.Code, IDH.status, name) %>%
        mutate(n_clusters = n()) %>%
        filter(n_clusters > 1) %>%
        ungroup(),
      aes(x = cluster_name, y = value, group = Patient.Code),
      alpha = 0.2,
      color = "gray70",
      size = 0.5
    ) +
    geom_errorbar(
      aes(ymin = Mean - SE, ymax = Mean + SE, color = cluster_name),
      width = 0.2,
      position = position_dodge(0.3)
    ) +
    geom_point(
      data = data,
      aes(x = cluster_name, y = value, color = cluster_name),
      shape = 21,
      alpha = 0.4,
      size = 1,
      position = position_jitter(width = 0)
    ) +
    geom_point(aes(color = cluster_name), size = 3, position = position_dodge(0.3)) +
    facet_wrap(vars(IDH.status, name), nrow = length(unique(data$IDH.status)), scales = "free_y") +
    geom_blank(data = y_range, aes(x = 1, y = y_max), inherit.aes = FALSE) +
    geom_blank(data = y_range, aes(x = 1, y = y_min), inherit.aes = FALSE) +
    theme_paper(14) +
    labs(x = NULL, y = NULL) +
    theme(
      strip.background = element_rect(fill = "white", color = "white"),
      strip.text = element_text(face = "bold", size = 10),
      legend.position = "none",
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.margin = margin(t = 10, r = 10, b = 10, l = 10, unit = "pt")
    ) +
    scale_color_manual(values = profile_colors, guide = "none") +
    stat_pvalue_manual(
      stat_test_data %>% filter(grepl("^0\\.", p.signif)),
      label = "p.signif",
      tip.length = 0.02,
      step.increase = 0,
      hide.ns = !show_ns,
      size = 3,
      bracket.size = 0.6
    ) +
    stat_pvalue_manual(
      stat_test_data %>% filter(grepl("^\\*+$", p.signif)),
      label = "p.signif",
      tip.length = 0.02,
      step.increase = 0,
      hide.ns = !show_ns,
      size = 6,
      bracket.size = 0.6
    )

  list(plot = plot, pairwise = lm_stat_within)
}

patient_metadata <- readr::read_csv(patient_metadata_path, show_col_types = FALSE) %>%
  transmute(
    patient_id = normalize_patient_id(PatientCode),
    IDH.status = `IDH status`
  ) %>%
  filter(IDH.status %in% c("IDHwt", "IDHmut"))

continuous_vars <- c("ADC", "FA", "Gabs", "Y", "CBV", "MTT", "K2", "VSI")

voxels_long <- read_parquet(
  voxel_parquet_path,
  col_select = c("patient", "seq", "i", "j", "k", "mre_profile", "value")
) %>%
  as_tibble() %>%
  mutate(
    patient_id = normalize_patient_id(patient),
    feature = canonicalize_seq(seq),
    mre_profile = as.integer(mre_profile),
    value = as.numeric(value)
  ) %>%
  filter(feature %in% continuous_vars) %>%
  select(patient_id, i, j, k, mre_profile, feature, value)

mri_data <- voxels_long %>%
  pivot_wider(names_from = feature, values_from = value) %>%
  left_join(patient_metadata, by = "patient_id") %>%
  filter(IDH.status %in% c("IDHwt", "IDHmut"))

y_outliers <- identify_outliers_iqr(mri_data$Y, group = mri_data$patient_id)
gabs_outliers <- identify_outliers_iqr(mri_data$Gabs, group = mri_data$patient_id)
all_outliers <- unique(c(y_outliers, gabs_outliers))

mri_data_clean <- mri_data[setdiff(seq_len(nrow(mri_data)), all_outliers), ] %>%
  select(-i, -j, -k)

diffusion_outcomes <- intersect(c("ADC", "FA"), names(mri_data_clean))
perfusion_outcomes <- intersect(c("CBV", "MTT", "K2", "VSI"), names(mri_data_clean))
mre_profile_outcomes <- c(diffusion_outcomes, perfusion_outcomes)

if (length(mre_profile_outcomes) == 0) {
  stop("No diffusion/perfusion outcomes available for MRE profile analysis.")
}

fit_results <- setNames(
  lapply(mre_profile_outcomes, function(outcome_name) {
    fit_mre_profile_model(mri_data_clean %>% filter(K2 > -30), outcome_name)
  }),
  mre_profile_outcomes
)

common_levels <- Reduce(intersect, lapply(fit_results, `[[`, "observed_profile_levels"))
if (length(common_levels) != length(profile_levels)) {
  stop("Expected all four MRE profile levels for tumor_voxels_mre_profile_all.pdf.")
}

plot_data <- bind_rows(lapply(fit_results, `[[`, "predicted_data")) %>%
  mutate(
    IDH.status = factor(IDH.status, levels = c("IDHwt", "IDHmut")),
    name = factor(name, levels = c(perfusion_outcomes, diffusion_outcomes)),
    cluster_name = factor(as.character(cluster_name), levels = profile_levels)
  ) %>%
  filter(!(value < -30 & name == "K2"))

comparison_results <- analyze_mre_profile_comparisons(plot_data, show_ns = FALSE)

mre_profile_plot <- comparison_results$plot +
  scale_y_continuous(
    breaks = waiver(),
    labels = function(x) {
      x_non_na <- x[!is.na(x)]
      if (length(x_non_na) <= 1) {
        return(scales::label_number(accuracy = 1, trim = FALSE)(x))
      }

      for (digits_try in 0:6) {
        labels_try <- scales::label_number(
          accuracy = 10^(-digits_try),
          trim = FALSE
        )(x_non_na)

        if (length(unique(labels_try)) == length(labels_try)) {
          labels <- rep(NA_character_, length(x))
          labels[!is.na(x)] <- labels_try
          return(labels)
        }
      }

      scales::label_number(accuracy = 10^(-6), trim = FALSE)(x)
    },
    position = "left"
  ) +
  theme(
    legend.position = "none",
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = 11)
  ) +
  guides(
    color = "none",
    fill = "none",
    shape = "none",
    linetype = "none",
    alpha = "none",
    size = "none"
  )

ggsave(
  filename = file.path(figure_dir, "tumor_voxels_mre_profile_all.pdf"),
  plot = mre_profile_plot,
  width = 5.7 * 1.1,
  height = 3.6 * 1.1,
  dpi = 300
)
