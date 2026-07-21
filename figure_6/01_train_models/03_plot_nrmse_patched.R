suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(readr)
})

source("src/plotting.R")

response_names <- c(
  "REACTOME_ELECTRIC_TRANSMISSION_ACROSS_GAP_JUNCTIONS",
  "REACTOME_CDH11_HOMOTYPIC_AND_HETEROTYPIC_INTERACTIONS"
)

for (response_name in response_names) {

roi_results_dir <- file.path("data/intermediate/figure_6/train_models/01", response_name)
patched_results_dir <- file.path("data/intermediate/figure_6/train_models/02", response_name)
figure_path <- file.path(
  "outputs/figures/figure_6",
  paste0(response_name, "_nrmse_patched_comparison.pdf")
)

modality_levels <- c("diffusion", "MRE", "MRE_diffusion")

modality_labels <- c(
  "diffusion" = "Diffusion",
  "MRE" = "MRE",
  "MRE_diffusion" = "MRE + Diffusion"
)

comparison_levels <- rev(c(
  "Diffusion (ROI-level)",
  "Diffusion (Patched)",
  "MRE (ROI-level)",
  "MRE (Patched)",
  "MRE + Diffusion (ROI-level)",
  "MRE + Diffusion (Patched)"
))

summary_df <- bind_rows(
  read_csv(file.path(roi_results_dir, "summary_metrics.csv"), show_col_types = FALSE) %>%
    mutate(model_level = "ROI-level"),
  read_csv(file.path(patched_results_dir, "summary_metrics.csv"), show_col_types = FALSE) %>%
    mutate(model_level = "Patched")
) %>%
  filter(.data$modality %in% modality_levels) %>%
  mutate(
    modality = factor(.data$modality, levels = modality_levels),
    comparison_label = factor(
      paste0(modality_labels[as.character(.data$modality)], " (", .data$model_level, ")"),
      levels = comparison_levels
    ),
    nRMSE_perm_p_value_adj = p.adjust(.data$nRMSE_perm_p_value, method = "BH"),
    p_value_label = case_when(
      is.na(.data$nRMSE_perm_p_value_adj) ~ NA_character_,
      .data$nRMSE_perm_p_value_adj < 0.001 ~ "p < 0.001",
      TRUE ~ paste0("p = ", formatC(.data$nRMSE_perm_p_value_adj, format = "f", digits = 3))
    )
  )

perm_scores_df <- bind_rows(
  read_csv(file.path(roi_results_dir, "permutation_nrmse_scores.csv"), show_col_types = FALSE) %>%
    mutate(model_level = "ROI-level"),
  read_csv(file.path(patched_results_dir, "permutation_nrmse_scores.csv"), show_col_types = FALSE) %>%
    mutate(model_level = "Patched")
) %>%
  filter(.data$modality %in% modality_levels) %>%
  mutate(
    modality = factor(.data$modality, levels = modality_levels),
    comparison_label = factor(
      paste0(modality_labels[as.character(.data$modality)], " (", .data$model_level, ")"),
      levels = comparison_levels
    )
  )

max_nrmse <- max(
  c(
    summary_df$nRMSE_ci_upper,
    perm_scores_df$nRMSE
  ),
  na.rm = TRUE
)

summary_df <- summary_df %>%
  mutate(
    label_x = 0,
    violin_fill = if_else(.data$model_level == "Patched", "Patched", "ROI-level"),
    point_fill = if_else(.data$model_level == "Patched", "#D9D9D9", "white")
  )

perm_scores_df <- perm_scores_df %>%
  mutate(violin_fill = if_else(.data$model_level == "Patched", "Patched", "ROI-level"))

plot_x_max <- max_nrmse * 1.02

dir.create(dirname(figure_path), recursive = TRUE, showWarnings = FALSE)

p <- ggplot() +
  geom_violin(
    data = perm_scores_df,
    aes(
      x = nRMSE,
      y = comparison_label,
      group = comparison_label,
      fill = violin_fill
    ),
    color = NA,
    alpha = 0.8,
    trim = FALSE
  ) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.5, color = "#B22222") +
  geom_segment(
    data = summary_df,
    aes(
      x = nRMSE_ci_lower,
      xend = nRMSE_ci_upper,
      y = comparison_label,
      yend = comparison_label
    ),
    linewidth = 0.9,
    color = "black"
  ) +
  geom_point(
    data = summary_df,
    aes(x = nRMSE, y = comparison_label, fill = point_fill),
    size = 2.5,
    shape = 21,
    stroke = 0.5,
    color = "black"
  ) +
  geom_text(
    data = summary_df,
    aes(x = label_x, y = comparison_label, label = p_value_label),
    hjust = 0,
    size = 3,
    na.rm = TRUE
  ) +
  coord_cartesian(xlim = c(0, plot_x_max), clip = "off") +
  labs(
    x = NULL,
    y = NULL,
    title = response_name
  ) +
  scale_fill_manual(
    values = c("ROI-level" = "grey80", "Patched" = "grey60", "white" = "white", "#D9D9D9" = "#D9D9D9"),
    guide = "none"
  ) +
  theme_paper(12) +
  theme(
    plot.title = element_text(face = "bold", size = 10, hjust = 0),
    panel.border = element_rect(linewidth = 0.5)
  ) +
  scale_y_discrete(position = "left") +
  scale_x_continuous(breaks = c(0, 0.5, 1))

ggsave(
  filename = figure_path,
  plot = p,
  width = 4.5,
  height = 4.25,
  units = "in",
  dpi = 300
)
}
