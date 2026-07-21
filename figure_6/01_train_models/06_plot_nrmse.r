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
results_dir <- file.path("data/intermediate/figure_6/train_models/01", response_name)
summary_path <- file.path(results_dir, "summary_metrics.csv")
perm_scores_path <- file.path(results_dir, "permutation_nrmse_scores.csv")
figure_path <- file.path(
  "outputs/figures/figure_6",
  paste0(response_name, "_nrmse.pdf")
)

modality_levels <- c(
  #"anatomical",
  "diffusion",
  #"perfusion",
  #"anatomical_diffusion",
  #"anatomical_perfusion",
  #"anatomical_perfusion_diffusion",
  "MRE",
  "MRE_diffusion",
  "MRE_anatomical",
  "MRE_anatomical_diffusion",
  "MRE_anatomical_perfusion",
  "MRE_anatomical_perfusion_diffusion"
)

modality_labels <- c(
  "anatomical" = "Anatomical",
  "diffusion" = "Diffusion",
  "perfusion" = "Perfusion",
  "anatomical_diffusion" = "Anatomical + Diffusion",
  "anatomical_perfusion" = "Anatomical + Perfusion",
  "anatomical_perfusion_diffusion" = "Anatomical + Perfusion + Diffusion",
  "MRE" = "MRE",
  "MRE_anatomical" = "MRE + Anatomical",
  "MRE_diffusion" = "MRE + Diffusion",
  "MRE_anatomical_diffusion" = "MRE + Anatomical + Diffusion",
  "MRE_anatomical_perfusion" = "MRE + Anatomical + Perfusion",
  "MRE_anatomical_perfusion_diffusion" = "MRE + Anatomical + Perfusion + Diffusion"
)

summary_df <- read_csv(summary_path, show_col_types = FALSE) %>%
  filter(.data$modality %in% modality_levels) %>%
  mutate(
    modality = factor(.data$modality, levels = rev(modality_levels)),
    modality_label = factor(
      modality_labels[as.character(.data$modality)],
      levels = rev(unname(modality_labels[modality_levels]))
    ),
    nRMSE_perm_p_value_adj = p.adjust(.data$nRMSE_perm_p_value, method = "BH"),
    p_value_label = case_when(
      is.na(.data$nRMSE_perm_p_value_adj) ~ NA_character_,
      .data$nRMSE_perm_p_value_adj < 0.001 ~ "p < 0.001",
      TRUE ~ paste0("p = ", formatC(.data$nRMSE_perm_p_value_adj, format = "f", digits = 3))
    )
  )

perm_scores_df <- read_csv(perm_scores_path, show_col_types = FALSE) %>%
  filter(.data$modality %in% modality_levels) %>%
  mutate(
    modality = factor(.data$modality, levels = rev(modality_levels)),
    modality_label = factor(
      modality_labels[as.character(.data$modality)],
      levels = rev(unname(modality_labels[modality_levels]))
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
  mutate(label_x = 0)

plot_x_max <- max_nrmse * 1.02

dir.create(dirname(figure_path), recursive = TRUE, showWarnings = FALSE)

p <- ggplot() +
  geom_violin(
    data = perm_scores_df,
    aes(x = nRMSE, y = modality_label, group = modality_label),
    fill = "grey80",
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
      y = modality_label,
      yend = modality_label
    ),
    linewidth = 0.9,
    color = "black"
  ) +
  geom_point(
    data = summary_df,
    aes(x = nRMSE, y = modality_label),
    size = 2.5,
    shape = 21,
    stroke = 0.5,
    fill = "white",
    color = "black"
  ) +
  geom_text(
    data = summary_df,
    aes(x = label_x, y = modality_label, label = p_value_label),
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
  height = 3.75,
  units = "in",
  dpi = 300
)
}
