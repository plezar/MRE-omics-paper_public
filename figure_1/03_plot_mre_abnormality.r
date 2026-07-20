library(arrow)
library(cowplot)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(lme4)
library(patchwork)
library(performance)
library(purrr)
library(readr)
library(rstatix)
library(stringr)
library(tibble)
library(tidyr)
library(viridisLite)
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
region_levels <- label_names("segmentation")
vessel_levels <- label_names("vessel_type")
habitat_levels <- label_names("hts")
net_levels <- label_names("net")

palette_mre_profile <- label_palette("profile")
palette_anatomical_region <- label_palette("segmentation")
vessel_palette <- label_palette("vessel_type")
habitat_palette <- label_palette("hts")
palette_net <- label_palette("net")
idh_labels <- c("IDHwt" = "IDH-WT", "IDHmut" = "IDH-Mut")

patient_metadata <- readr::read_csv(patient_metadata_path, show_col_types = FALSE) %>%
  rename(IDH.status = `IDH status`) %>%
  mutate(patient_id = as.character(PatientCode)) %>%
  select(patient_id, IDH.status)

patient_lookup <- patient_metadata %>%
  arrange(patient_id) %>%
  mutate(Patient = factor(row_number(), levels = seq_len(n()))) %>%
  select(patient_id, Patient)

quad_levels <- c("Soft-Elastic", "Stiff-Elastic", "Stiff-Fluidic", "Soft-Fluidic")
quad_df <- tibble(
  xmin = c(-pi, -pi / 2, 0, pi / 2),
  xmax = c(-pi / 2, 0, pi / 2, pi),
  ymin = -Inf,
  ymax = Inf,
  profile = factor(
    c("Soft-Elastic", "Stiff-Elastic", "Stiff-Fluidic", "Soft-Fluidic"),
    levels = profile_levels
  )
)

assign_profile <- function(gabs_centered, y_centered) {
  case_when(
    gabs_centered < 0 & y_centered < 0 ~ "Soft-Elastic",
    gabs_centered < 0 & y_centered > 0 ~ "Soft-Fluidic",
    gabs_centered > 0 & y_centered < 0 ~ "Stiff-Elastic",
    gabs_centered > 0 & y_centered > 0 ~ "Stiff-Fluidic",
    TRUE ~ NA_character_
  )
}

fit_icc <- function(data, response, idh_status, model_label = response) {
  model_data <- data %>%
    filter(is.finite(.data[[response]]), !is.na(Patient))

  if (idh_status != "all") {
    model_data <- model_data %>% filter(IDH.status == idh_status)
  }

  fit <- lmer(
    as.formula(paste(response, "~ 1 + (1 | Patient)")),
    data = model_data
  )
  icc_values <- performance::icc(fit)

  tibble(
    model = model_label,
    IDH.status = idh_status,
    n_voxels = nrow(model_data),
    n_patients = n_distinct(model_data$Patient),
    ICC_adjusted = icc_values$ICC_adjusted,
    ICC_unadjusted = icc_values$ICC_unadjusted
  )
}

build_polar_hist_plot <- function(data, idh_status, y_breaks, bin_width) {
  plot_data <- data %>%
    filter(IDH.status == idh_status) %>%
    mutate(
      theta_profile = case_when(
        theta_mid < -pi / 2 ~ "Soft-Elastic",
        theta_mid < 0 ~ "Stiff-Elastic",
        theta_mid < pi / 2 ~ "Stiff-Fluidic",
        TRUE ~ "Soft-Fluidic"
      ),
      theta_profile = factor(theta_profile, levels = profile_levels)
    )

  ggplot(plot_data, aes(x = theta_mid, y = freq)) +
    geom_rect(
      data = quad_df,
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = profile),
      alpha = 0,
      inherit.aes = FALSE
    ) +
    geom_vline(
      xintercept = c(-pi, -pi / 2, 0, pi / 2),
      linetype = "dashed"
    ) +
    geom_col(
      aes(fill = theta_profile),
      color = "black",
      alpha = 1,
      width = bin_width,
      linewidth = 0.2
    ) +
    coord_polar(start = -pi) +
    facet_wrap(~Patient, nrow = 2) +
    scale_x_continuous(
      limits = c(-pi, pi),
      breaks = c(-pi, -pi / 2, 0, pi / 2, pi),
      labels = NULL
    ) +
    scale_fill_manual(values = palette_mre_profile, drop = FALSE) +
    scale_y_continuous(breaks = y_breaks, expand = c(0, 0)) +
    theme_paper(12) +
    theme(
      legend.position = "none",
      strip.background = element_blank()
    ) +
    labs(x = NULL, y = "Volume fraction")
}

resolve_density_palette <- function(palette, bins) {
  n_colors <- max(bins + 1, 2)
  viridis_options <- c(
    "magma", "inferno", "plasma", "viridis",
    "cividis", "rocket", "mako", "turbo"
  )

  if (is.function(palette)) {
    return(unname(palette(n_colors)))
  }

  if (length(palette) == 1 && palette %in% viridis_options) {
    return(viridisLite::viridis(n_colors, option = palette))
  }

  grDevices::colorRampPalette(unname(palette))(max(n_colors, length(palette)))
}

blend_hex <- function(color, target = "#FFFFFF", weight = 0.5) {
  color_rgb <- grDevices::col2rgb(color)
  target_rgb <- grDevices::col2rgb(target)
  blended_rgb <- round((1 - weight) * color_rgb + weight * target_rgb)

  grDevices::rgb(
    blended_rgb[1],
    blended_rgb[2],
    blended_rgb[3],
    maxColorValue = 255
  )
}

make_tonal_density_palette <- function(base_color) {
  c(
    blend_hex(base_color, target = "#FFFFFF", weight = 0.8),
    blend_hex(base_color, target = "#FFFFFF", weight = 0.35),
    base_color,
    blend_hex(base_color, target = "#000000", weight = 0.25)
  )
}

build_polar_density_plot <- function(data, idh_status, r_cap = 1, bins = 10, palette = "turbo") {
  plot_data <- data %>%
    filter(IDH.status == idh_status) %>%
    mutate(
      theta_deg = (theta * 180 / pi) %% 360,
      R_plot = pmin(R, r_cap)
    )
  fill_values <- resolve_density_palette(palette, bins = bins)

  ggplot(plot_data, aes(x = theta_deg, y = R_plot)) +
    stat_density_2d_filled(
      aes(fill = after_stat(level)),
      contour_var = "ndensity",
      bins = bins
    ) +
    facet_wrap(~Patient, nrow = 2) +
    scale_x_continuous(
      expand = expansion(0, 0),
      limits = c(0, 360),
      breaks = 0:3 * 90,
      labels = NULL
    ) +
    geom_vline(
      xintercept = c(0, 90, 180, 270),
      color = "white"
    ) +
    scale_y_continuous(
      expand = expansion(c(0, 0)),
      limits = c(0, r_cap)
    ) +
    scale_fill_manual(
      values = fill_values,
      name = "Voxel density",
      drop = FALSE
    ) +
    coord_radial() +
    theme_paper(12) +
    theme(
      strip.background = element_blank(),
      axis.ticks.x = element_blank(),
      aspect.ratio = 1
    ) +
    labs(x = NULL, y = "Abnormality magnitude")
}

build_polar_density_plots <- function(
  data,
  split_var,
  palette_list,
  split_levels,
  labels,
  idh_statuses = c("IDHwt", "IDHmut"),
  r_cap = 1,
  bins = 10,
  widths = c(5, 2)
) {
  split_name <- rlang::as_name(rlang::ensym(split_var))

  plot_list <- purrr::map(split_levels, function(split_level) {
    level_data <- data %>% filter(.data[[split_name]] == split_level)

    if (nrow(level_data) == 0) {
      return(NULL)
    }

    status_plots <- purrr::map(seq_along(idh_statuses), function(idx) {
      status_plot <- build_polar_density_plot(
        data = level_data,
        idh_status = idh_statuses[[idx]],
        r_cap = r_cap,
        bins = bins,
        palette = palette_list[[split_level]]
      ) + theme(
        panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.4)
      )

      if (idx > 1) {
        status_plot <- status_plot + theme(
          axis.text.y = element_blank(),
          axis.title.y = element_blank(),
          legend.position = "none"
        )
      }

      status_plot
    })

    wrap_plots(status_plots, nrow = 1, widths = widths) +
      plot_annotation(title = labels[[split_level]])
  })

  plot_list <- stats::setNames(plot_list, split_levels)
  plot_list[!vapply(plot_list, is.null, logical(1))]
}

calc_wilcox_vs_stiff_fluidic <- function(data, response_col, group_col = "quad") {
  test_formula <- as.formula(paste(response_col, "~", group_col))

  data %>%
    filter(!is.na(.data[[group_col]])) %>%
    group_by(IDH.status) %>%
    wilcox_test(test_formula) %>%
    adjust_pvalue(method = "BH") %>%
    add_significance("p.adj") %>%
    add_xy_position(x = group_col, fun = "max", step.increase = 0.05) %>%
    filter(group1 == "Stiff-Fluidic" | group2 == "Stiff-Fluidic")
}

summarize_context_given_profile <- function(data, context_levels) {
  count_df <- data %>%
    filter(!is.na(profile), !is.na(context), !is.na(IDH.status)) %>%
    mutate(context = factor(context, levels = context_levels)) %>%
    group_by(patient_id, IDH.status, profile, context) %>%
    summarise(n_context = n(), .groups = "drop") %>%
    group_by(patient_id, IDH.status) %>%
    complete(
      profile = factor(profile_levels, levels = profile_levels),
      context = factor(context_levels, levels = context_levels),
      fill = list(n_context = 0L)
    ) %>%
    ungroup() %>%
    group_by(patient_id, IDH.status, profile) %>%
    mutate(
      N_profile = sum(n_context, na.rm = TRUE),
      n_other = N_profile - n_context,
      frac_profile = ifelse(N_profile > 0, n_context / N_profile, NA_real_)
    ) %>%
    ungroup()

  baseline_df <- data %>%
    filter(!is.na(profile), !is.na(context), !is.na(IDH.status)) %>%
    mutate(context = factor(context, levels = context_levels)) %>%
    group_by(patient_id, IDH.status, context) %>%
    summarise(n_context_tumor = n(), .groups = "drop") %>%
    group_by(patient_id, IDH.status) %>%
    complete(
      context = factor(context_levels, levels = context_levels),
      fill = list(n_context_tumor = 0L)
    ) %>%
    ungroup() %>%
    group_by(patient_id, IDH.status) %>%
    mutate(
      N_tumor = sum(n_context_tumor, na.rm = TRUE),
      p_tumor = ifelse(N_tumor > 0, n_context_tumor / N_tumor, NA_real_)
    ) %>%
    ungroup()

  patient_df <- count_df %>%
    left_join(
      baseline_df %>% select(patient_id, IDH.status, context, p_tumor),
      by = c("patient_id", "IDH.status", "context")
    ) %>%
    mutate(
      enrichment_oe = ifelse(
        is.finite(frac_profile) & is.finite(p_tumor) & p_tumor > 0,
        frac_profile / p_tumor,
        NA_real_
      ),
      log2_enrichment_oe = ifelse(
        is.finite(enrichment_oe) & enrichment_oe > 0,
        log2(enrichment_oe),
        NA_real_
      )
    )

  tests_df <- patient_df %>%
    filter(is.finite(log2_enrichment_oe)) %>%
    group_by(IDH.status, profile, context) %>%
    summarise(
      n_patients = n(),
      p_value = ifelse(
        n() >= 2,
        suppressWarnings(wilcox.test(log2_enrichment_oe, mu = 0, exact = FALSE)$p.value),
        NA_real_
      ),
      .groups = "drop"
    ) %>%
    mutate(
      sig_label = case_when(
        p_value < 0.001 ~ "***",
        p_value < 0.01 ~ "**",
        p_value < 0.05 ~ "*",
        TRUE ~ ""
      )
    )

  enrichment_df <- patient_df %>%
    group_by(IDH.status, profile, context) %>%
    summarise(
      mean_oe = mean(enrichment_oe, na.rm = TRUE),
      mean_log2_oe = mean(log2_enrichment_oe, na.rm = TRUE),
      se_log2_oe = sd(log2_enrichment_oe, na.rm = TRUE) / sqrt(sum(is.finite(log2_enrichment_oe))),
      .groups = "drop"
    ) %>%
    left_join(tests_df, by = c("IDH.status", "profile", "context")) %>%
    mutate(
      profile = factor(profile, levels = profile_levels),
      context = factor(context, levels = context_levels)
    )

  prob_df <- count_df %>%
    group_by(IDH.status, profile, context) %>%
    summarise(
      prob = mean(frac_profile, na.rm = TRUE),
      se = sd(frac_profile, na.rm = TRUE) / sqrt(sum(is.finite(frac_profile))),
      .groups = "drop"
    ) %>%
    mutate(
      lower_prob = pmax(0, prob - 1.96 * se),
      upper_prob = pmin(1, prob + 1.96 * se),
      profile = factor(profile, levels = profile_levels),
      context = factor(context, levels = context_levels)
    )

  baseline_prob_df <- baseline_df %>%
    group_by(IDH.status, context) %>%
    summarise(
      overall_prob = mean(p_tumor, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(context = factor(context, levels = context_levels))

  list(
    patient = patient_df,
    enrichment = enrichment_df,
    prob = prob_df,
    baseline = baseline_prob_df,
    counts = count_df
  )
}

make_context_given_profile_plot <- function(
  prob_df,
  enrichment_df,
  baseline_df,
  patient_df,
  context_levels,
  x_label,
  idh_status = "IDHwt",
  point_text_size = 6,
  facet_by_idh = NULL
) {
  dodge_width <- 0.7
  if (is.null(facet_by_idh)) {
    facet_by_idh <- length(idh_status) > 1
  }

  plot_prob_df <- prob_df %>% filter(IDH.status %in% idh_status)
  baseline_segments <- baseline_df %>% filter(IDH.status %in% idh_status)
  patient_plot_df <- patient_df %>% filter(IDH.status %in% idh_status)

  sig_enrichment_labels <- prob_df %>%
    left_join(
      enrichment_df %>% select(IDH.status, profile, context, mean_oe, p_value, sig_label),
      by = c("IDH.status", "profile", "context")
    ) %>%
    filter(
      IDH.status %in% idh_status,
      !is.na(p_value),
      p_value < 0.05,
      mean_oe > 1,
      sig_label != ""
    ) %>%
    mutate(label_y = pmin(1.05, upper_prob - 0.02))

  p <- ggplot(
    plot_prob_df,
    aes(x = context, y = prob, color = profile, group = profile)
  ) +
    geom_errorbar(
      data = baseline_segments,
      aes(x = context, ymin = overall_prob, ymax = overall_prob),
      inherit.aes = FALSE,
      color = "grey25",
      linetype = "dashed",
      linewidth = 0.6,
      width = 0.8
    ) +
    geom_errorbar(
      aes(ymin = lower_prob, ymax = upper_prob),
      position = position_dodge(width = dodge_width),
      width = 0.2,
      linewidth = 0.6
    ) +
    geom_point(
      data = patient_plot_df,
      aes(x = context, y = frac_profile, color = profile),
      inherit.aes = FALSE,
      shape = 21,
      alpha = 0.4,
      size = 1,
      position = position_dodge(width = dodge_width)
    ) +
    geom_point(position = position_dodge(width = dodge_width), size = 3) +
    geom_text(
      data = sig_enrichment_labels,
      aes(y = label_y, label = sig_label),
      position = position_dodge(width = dodge_width),
      vjust = 0,
      size = point_text_size,
      show.legend = FALSE
    ) +
    scale_x_discrete(
      drop = FALSE,
      limits = context_levels,
      labels = stats::setNames(context_levels, as.character(seq_along(context_levels)))
    ) +
    scale_color_manual(values = palette_mre_profile, drop = FALSE) +
    scale_y_continuous(labels = scales::label_number(accuracy = 0.1)) +
    labs(
      x = x_label,
      y = "Est. probability",
      color = "MRE profile"
    ) +
    theme_paper(14) +
    theme(strip.background = element_blank())

  if (facet_by_idh) {
    p <- p + facet_wrap(~IDH.status)
  }

  p
}

save_context_plots <- function(result, context_levels, x_label, file_stem, width = 5, height = 2.25) {
  p <- make_context_given_profile_plot(
    prob_df = result$prob,
    enrichment_df = result$enrichment,
    baseline_df = result$baseline,
    patient_df = result$counts,
    context_levels = context_levels,
    x_label = x_label,
    idh_status = "IDHwt",
    point_text_size = 6
  )

  ggsave(
    filename = file.path(figure_dir, paste0(file_stem, ".pdf")),
    plot = p + theme(legend.position = "none"),
    width = width,
    height = height
  )
  ggsave(
    filename = file.path(figure_dir, paste0(file_stem, "_legend.pdf")),
    plot = p + theme(legend.position = "right"),
    width = width,
    height = height
  )

  p
}

voxel_df <- read_parquet(
  voxel_parquet_path,
  col_select = c("patient", "seq", "i", "j", "k", "region", "net", "value")
) %>%
  as_tibble() %>%
  mutate(
    patient_id = as.character(patient),
    seq = as.character(seq),
    region = as.character(region),
    net = as.integer(net),
    value = as.numeric(value),
    feature = case_when(
      seq == "MRE_Gabs_wmnorm_mean" ~ "Gabs",
      seq == "MRE_Y_wmnorm_mean" ~ "Y",
      seq == "HTS" ~ "HTS",
      seq == "VAI_peak_shift_image" ~ "VAI_peak_shift_image",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(feature)) %>%
  select(patient_id, i, j, k, region, net, feature, value) %>%
  pivot_wider(names_from = feature, values_from = value) %>%
  left_join(patient_lookup, by = "patient_id") %>%
  filter(!is.na(Patient), !is.na(Gabs), !is.na(Y)) %>%
  mutate(
    Gabs_log = log(Gabs + 1),
    Y_log = log(Y + 1),
    Gabs_centered = Gabs_log - log(2),
    Y_centered = Y_log - log(2),
    R = sqrt(Gabs_centered^2 + Y_centered^2),
    theta = atan2(Y_centered, Gabs_centered),
    profile = factor(
      ifelse(
        Gabs > 0 & Y > 0,
        assign_profile(Gabs_centered, Y_centered),
        NA_character_
      ),
      levels = profile_levels
    ),
    region = factor(region, levels = region_levels),
    Patient = factor(as.numeric(Patient), levels = sort(unique(as.numeric(Patient))))
  ) %>%
  left_join(patient_metadata, by = "patient_id")

dropped_profile <- voxel_df %>%
  summarise(n_voxels = n(), n_profile_na = sum(is.na(profile))) %>%
  mutate(frac_profile_na = n_profile_na / n_voxels)
print(dropped_profile)

dropped_profile_by_patient <- voxel_df %>%
  group_by(patient_id) %>%
  summarise(
    n_voxels = n(),
    n_profile_na = sum(is.na(profile)),
    frac_profile_na = n_profile_na / n_voxels,
    .groups = "drop"
  )
print(dropped_profile_by_patient)

icc_diagnostics <- bind_rows(
  fit_icc(voxel_df, "Gabs_log", "all", "Gabs"),
  fit_icc(voxel_df, "Y_log", "all", "Y"),
  fit_icc(voxel_df, "R", "IDHwt"),
  fit_icc(voxel_df, "theta", "IDHwt"),
  fit_icc(voxel_df, "R", "IDHmut"),
  fit_icc(voxel_df, "theta", "IDHmut")
)

write_csv(
  icc_diagnostics,
  file.path(result_dir, "mre_abnormality_icc_diagnostics.csv")
)

plot_df <- voxel_df %>%
  filter(is.finite(R), is.finite(theta), !is.na(profile), !is.na(IDH.status))

bins <- 40
bin_edges <- seq(-pi, pi, length.out = bins + 1)

plot_hist <- plot_df %>%
  mutate(
    theta_bin = cut(
      theta,
      breaks = bin_edges,
      include.lowest = TRUE,
      right = FALSE
    )
  ) %>%
  group_by(Patient, theta_bin) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(Patient) %>%
  mutate(freq = n / sum(n)) %>%
  ungroup() %>%
  mutate(
    bin_idx = as.integer(theta_bin),
    theta_mid = (bin_edges[bin_idx] + bin_edges[bin_idx + 1]) / 2
  ) %>%
  left_join(patient_lookup, by = "Patient") %>%
  left_join(patient_metadata, by = "patient_id") %>%
  mutate(Patient = factor(as.numeric(Patient), levels = sort(unique(as.numeric(Patient)))))

p_hist_wt <- build_polar_hist_plot(
  data = plot_hist,
  idh_status = "IDHwt",
  y_breaks = c(0, 0.05),
  bin_width = diff(bin_edges)[1]
)
p_hist_mut <- build_polar_hist_plot(
  data = plot_hist,
  idh_status = "IDHmut",
  y_breaks = c(0, 0.05),
  bin_width = diff(bin_edges)[1]
) + theme(
  axis.text.y = element_blank(),
  axis.title.y = element_blank()
)

p_hist <- p_hist_wt + p_hist_mut + plot_layout(widths = c(5, 2), heights = c(1, 0.05 / 0.05))

ggsave(
  filename = file.path(figure_dir, "all_voxels_abnormality_direction.pdf"),
  plot = p_hist,
  width = 10,
  height = 10
)

r_cap <- 0.75
p_density_wt <- build_polar_density_plot(
  data = plot_df,
  idh_status = "IDHwt",
  r_cap = r_cap,
  palette = "turbo"
) + theme(
  panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.4)
)
p_density_mut <- build_polar_density_plot(
  data = plot_df,
  idh_status = "IDHmut",
  r_cap = r_cap,
  palette = "turbo"
) + theme(
  axis.text.y = element_blank(),
  axis.title.y = element_blank(),
  legend.position = "none",
  panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.4)
)

p_density <- p_density_wt + p_density_mut + plot_layout(widths = c(5, 2))

ggsave(
  filename = file.path(figure_dir, "all_voxels_abnormality_direction_magnitude.pdf"),
  plot = p_density,
  width = 10,
  height = 10
)

region_density_palettes <- purrr::map(
  palette_anatomical_region[region_levels],
  make_tonal_density_palette
)
region_density_labels <- stats::setNames(
  c("CET", "Edema", "Necrosis"),
  region_levels
)
region_density_data <- plot_df %>%
  mutate(region = factor(region, levels = region_levels)) %>%
  filter(!is.na(region))

region_density_plots <- build_polar_density_plots(
  data = region_density_data,
  split_var = region,
  palette_list = region_density_palettes,
  split_levels = region_levels,
  labels = region_density_labels,
  r_cap = r_cap,
  bins = 10
)

purrr::iwalk(region_density_plots, function(plot_obj, region_name) {
  ggsave(
    filename = file.path(
      figure_dir,
      paste0("all_voxels_abnormality_direction_magnitude_region_", region_name, ".pdf")
    ),
    plot = plot_obj,
    width = 10,
    height = 10
  )
})

habitat_density_palettes <- purrr::map(
  habitat_palette[habitat_levels],
  make_tonal_density_palette
)
habitat_density_data <- plot_df %>%
  mutate(
    hts_code = as.integer(round(HTS)),
    habitat = case_when(
      hts_code == 1L ~ habitat_levels[[1]],
      hts_code == 2L ~ habitat_levels[[2]],
      hts_code == 3L ~ habitat_levels[[3]],
      hts_code == 4L ~ habitat_levels[[4]],
      TRUE ~ NA_character_
    ),
    habitat = factor(habitat, levels = habitat_levels)
  ) %>%
  filter(!is.na(habitat))

habitat_density_plots <- build_polar_density_plots(
  data = habitat_density_data,
  split_var = habitat,
  palette_list = habitat_density_palettes,
  split_levels = habitat_levels,
  labels = stats::setNames(habitat_levels, habitat_levels),
  r_cap = r_cap,
  bins = 10
)

purrr::iwalk(habitat_density_plots, function(plot_obj, habitat_name) {
  ggsave(
    filename = file.path(
      figure_dir,
      paste0("all_voxels_abnormality_direction_magnitude_habitat_", habitat_name, ".pdf")
    ),
    plot = plot_obj,
    width = 10,
    height = 10
  )
})

patient_profile <- plot_df %>%
  mutate(quad = factor(as.character(profile), levels = quad_levels)) %>%
  group_by(IDH.status, patient_id, quad) %>%
  summarise(n_vox = n(), .groups = "drop_last") %>%
  mutate(p = n_vox / sum(n_vox)) %>%
  ungroup()

profile_se_across_patients <- patient_profile %>%
  group_by(IDH.status, quad) %>%
  summarise(
    p_mean = mean(p, na.rm = TRUE),
    p_se = sd(p, na.rm = TRUE) / sqrt(sum(!is.na(p))),
    n_patients = sum(!is.na(p)),
    .groups = "drop"
  )

stat_test_fraction <- calc_wilcox_vs_stiff_fluidic(patient_profile, "p")

p_frac <- ggplot(profile_se_across_patients, aes(x = quad, y = p_mean, color = quad, fill = quad)) +
  geom_col(width = 0.7, alpha = 0.6) +
  geom_point(
    data = patient_profile %>% filter(!is.na(p)),
    aes(x = quad, y = p, color = quad),
    inherit.aes = FALSE,
    shape = 21,
    alpha = 0.4,
    size = 1,
    position = position_dodge(width = 0.7)
  ) +
  geom_errorbar(aes(ymin = p_mean - p_se, ymax = p_mean + p_se), width = 0.2) +
  facet_wrap(~IDH.status, scales = "free_x", labeller = labeller(IDH.status = idh_labels)) +
  stat_pvalue_manual(
    stat_test_fraction,
    label = "p.adj.signif",
    tip.length = 0.005,
    hide.ns = TRUE
  ) +
  labs(x = NULL, y = "Voxel fraction", fill = NULL) +
  theme_paper(12) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  scale_color_manual(values = palette_mre_profile, drop = FALSE) +
  scale_fill_manual(values = palette_mre_profile, drop = FALSE)

ggsave(
  filename = file.path(figure_dir, "MRE_all_voxels_binary_fraction.pdf"),
  plot = p_frac,
  width = 4.1,
  height = 3
)

abn_share <- plot_df %>%
  mutate(quad = factor(as.character(profile), levels = quad_levels)) %>%
  group_by(IDH.status, Patient, quad) %>%
  summarise(
    sumR = sum(R, na.rm = TRUE),
    n_vox = n(),
    .groups = "drop"
  ) %>%
  group_by(IDH.status, Patient) %>%
  mutate(
    sumR_total = sum(sumR, na.rm = TRUE),
    share_sumR = ifelse(sumR_total > 0, sumR / sumR_total, NA_real_)
  ) %>%
  ungroup() %>%
  complete(IDH.status, Patient, quad, fill = list(sumR = 0, n_vox = 0)) %>%
  group_by(IDH.status, Patient) %>%
  mutate(
    sumR_total = sum(sumR, na.rm = TRUE),
    share_sumR = ifelse(sumR_total > 0, sumR / sumR_total, NA_real_)
  ) %>%
  ungroup()

share_se_across_patients <- abn_share %>%
  group_by(IDH.status, quad) %>%
  summarise(
    share_mean = mean(share_sumR, na.rm = TRUE),
    share_se = sd(share_sumR, na.rm = TRUE) / sqrt(sum(!is.na(share_sumR))),
    n_patients = sum(!is.na(share_sumR)),
    .groups = "drop"
  )

stat_test_share <- calc_wilcox_vs_stiff_fluidic(abn_share, "share_sumR")

p_share <- ggplot(share_se_across_patients, aes(x = quad, y = share_mean, color = quad, fill = quad)) +
  geom_col(width = 0.7, alpha = 0.6) +
  geom_point(
    data = abn_share %>% filter(!is.na(share_sumR)),
    aes(x = quad, y = share_sumR, color = quad),
    inherit.aes = FALSE,
    shape = 21,
    alpha = 0.4,
    size = 1,
    position = position_dodge(width = 0.7)
  ) +
  geom_errorbar(aes(ymin = share_mean - share_se, ymax = share_mean + share_se), width = 0.2) +
  facet_wrap(~IDH.status, scales = "free_x", labeller = labeller(IDH.status = idh_labels)) +
  stat_pvalue_manual(
    stat_test_share,
    label = "p.adj.signif",
    tip.length = 0.005,
    hide.ns = TRUE
  ) +
  labs(x = NULL, y = "Abnormality share", fill = NULL) +
  theme_paper(12) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  scale_color_manual(values = palette_mre_profile, drop = FALSE) +
  scale_fill_manual(values = palette_mre_profile, drop = FALSE)

ggsave(
  filename = file.path(figure_dir, "MRE_all_voxels_binary_abnormality_share.pdf"),
  plot = p_share,
  width = 4.1,
  height = 3
)

region_data <- plot_df %>%
  mutate(context = factor(as.character(region), levels = region_levels)) %>%
  filter(!is.na(context))

vessel_data <- plot_df %>%
  mutate(
    vessel_code = as.integer(round(VAI_peak_shift_image)),
    context = dplyr::recode(
      vessel_code,
      `1` = "Art",
      `2` = "Art+",
      `3` = "AV",
      `4` = "Ven+",
      `5` = "Ven",
      .default = NA_character_
    ),
    context = factor(context, levels = vessel_levels)
  ) %>%
  filter(!is.na(context))

habitat_data <- plot_df %>%
  mutate(
    hts_code = as.integer(round(HTS)),
    context = case_when(
      hts_code == 1L ~ habitat_levels[[1]],
      hts_code == 2L ~ habitat_levels[[2]],
      hts_code == 3L ~ habitat_levels[[3]],
      hts_code == 4L ~ habitat_levels[[4]],
      TRUE ~ NA_character_
    ),
    context = factor(context, levels = habitat_levels)
  ) %>%
  filter(!is.na(context))

net_data <- plot_df %>%
  mutate(
    context = case_when(
      net == 1L ~ net_levels[[1]],
      net == 2L ~ net_levels[[2]],
      TRUE ~ NA_character_
    ),
    context = factor(context, levels = net_levels)
  ) %>%
  filter(!is.na(context))

region_res <- summarize_context_given_profile(region_data, region_levels)
vessel_res <- summarize_context_given_profile(vessel_data, vessel_levels)
habitat_res <- summarize_context_given_profile(habitat_data, habitat_levels)
net_res <- summarize_context_given_profile(net_data, net_levels)

p_region <- save_context_plots(
  result = region_res,
  context_levels = region_levels,
  x_label = "Anatomical region",
  file_stem = "MRE_profile_region_predicted_probability",
  width = 5,
  height = 2.25
)

for (region_name in region_levels) {
  p_region_single <- make_context_given_profile_plot(
    prob_df = region_res$prob %>% filter(context == region_name),
    enrichment_df = region_res$enrichment %>% filter(context == region_name),
    baseline_df = region_res$baseline %>% filter(context == region_name),
    patient_df = region_res$counts %>% filter(context == region_name),
    context_levels = region_name,
    x_label = "Anatomical region",
    idh_status = "IDHwt",
    point_text_size = 8
  )

  ggsave(
    filename = file.path(figure_dir, paste0("MRE_profile_", region_name, "_predicted_probability.pdf")),
    plot = p_region_single + theme(legend.position = "none"),
    width = 1.55,
    height = 2
  )
}

p_vessel <- save_context_plots(
  result = vessel_res,
  context_levels = vessel_levels,
  x_label = "Vessel type",
  file_stem = "MRE_profile_vesselType_predicted_probability",
  width = 5,
  height = 2.25
)

p_vessel_idhmut <- make_context_given_profile_plot(
  prob_df = vessel_res$prob,
  enrichment_df = vessel_res$enrichment,
  baseline_df = vessel_res$baseline,
  patient_df = vessel_res$counts,
  context_levels = vessel_levels,
  x_label = "Vessel type",
  idh_status = "IDHmut",
  point_text_size = 6
)

ggsave(
  filename = file.path(figure_dir, "MRE_profile_vesselType_predicted_probability_idhmut.pdf"),
  plot = p_vessel_idhmut + theme(legend.position = "none"),
  width = 5,
  height = 2.25
)
ggsave(
  filename = file.path(figure_dir, "MRE_profile_vesselType_predicted_probability_legend_idhmut.pdf"),
  plot = p_vessel_idhmut + theme(legend.position = "right"),
  width = 5,
  height = 2.25
)

p_habitat <- save_context_plots(
  result = habitat_res,
  context_levels = habitat_levels,
  x_label = "HTS",
  file_stem = "MRE_profile_habitat_HTS_predicted_probability",
  width = 5,
  height = 2.25
)

p_profile_lat_prob <- make_context_given_profile_plot(
  prob_df = habitat_res$prob %>% filter(context == "LAT"),
  enrichment_df = habitat_res$enrichment %>% filter(context == "LAT"),
  baseline_df = habitat_res$baseline %>% filter(context == "LAT"),
  patient_df = habitat_res$counts %>% filter(context == "LAT"),
  context_levels = "LAT",
  x_label = "HTS",
  idh_status = "IDHwt",
  point_text_size = 8
)

p_profile_vpe_prob <- make_context_given_profile_plot(
  prob_df = habitat_res$prob %>% filter(context == "VPE"),
  enrichment_df = habitat_res$enrichment %>% filter(context == "VPE"),
  baseline_df = habitat_res$baseline %>% filter(context == "VPE"),
  patient_df = habitat_res$counts %>% filter(context == "VPE"),
  context_levels = "VPE",
  x_label = "HTS",
  idh_status = "IDHwt",
  point_text_size = 8
)

ggsave(
  filename = file.path(figure_dir, "MRE_LAT_profile_predicted_probability.pdf"),
  plot = p_profile_lat_prob + theme(legend.position = "none"),
  width = 1.55,
  height = 2
)

ggsave(
  filename = file.path(figure_dir, "MRE_VPE_profile_predicted_probability.pdf"),
  plot = p_profile_vpe_prob + theme(legend.position = "none"),
  width = 1.55,
  height = 2
)

p_net <- save_context_plots(
  result = net_res,
  context_levels = net_levels,
  x_label = "NET",
  file_stem = "MRE_profile_NET_predicted_probability",
  width = 4,
  height = 2
)

p_net_net_prob <- make_context_given_profile_plot(
  prob_df = net_res$prob %>% filter(context == "NET"),
  enrichment_df = net_res$enrichment %>% filter(context == "NET"),
  baseline_df = net_res$baseline %>% filter(context == "NET"),
  patient_df = net_res$counts %>% filter(context == "NET"),
  context_levels = "NET",
  x_label = "NET",
  idh_status = "IDHwt",
  point_text_size = 6
)

p_net_edema_prob <- make_context_given_profile_plot(
  prob_df = net_res$prob %>% filter(context == "Edema"),
  enrichment_df = net_res$enrichment %>% filter(context == "Edema"),
  baseline_df = net_res$baseline %>% filter(context == "Edema"),
  patient_df = net_res$counts %>% filter(context == "Edema"),
  context_levels = "Edema",
  x_label = "NET",
  idh_status = "IDHwt",
  point_text_size = 6
)

ggsave(
  filename = file.path(figure_dir, "MRE_NET_profile_predicted_probability.pdf"),
  plot = p_net_net_prob + theme(legend.position = "none"),
  width = 1.55,
  height = 2
)

ggsave(
  filename = file.path(figure_dir, "MRE_Edema_profile_predicted_probability.pdf"),
  plot = p_net_edema_prob + theme(legend.position = "none"),
  width = 1.55,
  height = 2
)

print("Saved MRE abnormality figures and ICC diagnostics.")
