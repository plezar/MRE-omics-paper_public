suppressPackageStartupMessages({
  library(tidyverse)
  library(lme4)
  library(performance)
  library(ConsensusClusterPlus)
  library(ComplexHeatmap)
  library(circlize)
  library(NbClust)
  library(cowplot)
  library(emmeans)
  library(patchwork)
  library(gt)
  library(yaml)
})

source("src/plotting.R")

labels <- yaml::read_yaml("src/labels.yaml")

figure_dir <- "outputs/figures/figure_2"
results_dir <- "outputs/results/figure_2"
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

profile_palette <- label_palette("profile")
palette_mre_profile <- profile_palette[c("Soft-Elastic", "Soft-Fluidic", "Stiff-Elastic")]

extract_emmeans_df <- function(model, baseline, property_name) {
  emm <- emmeans(model, specs = ~ cluster_name)
  emm_df <- as.data.frame(emm)
  emm_df$p.value <- test(emm, null = baseline)$p.value
  emm_df$property <- property_name
  emm_df
}

build_scatter_with_marginals <- function(data, x_col, y_col, group_col, baseline, x_label, y_label) {
  x_sym <- rlang::sym(x_col)
  y_sym <- rlang::sym(y_col)
  group_sym <- rlang::sym(group_col)

  p_top <- data %>%
    ggplot(aes(x = !!group_sym, y = !!x_sym)) +
    geom_hline(yintercept = baseline, linetype = "dashed", color = "black") +
    geom_boxplot(aes(fill = !!group_sym, color = !!group_sym), alpha = 0.6, size = 0.5) +
    scale_fill_manual(values = palette_mre_profile) +
    scale_color_manual(values = palette_mre_profile) +
    theme_void() +
    theme(legend.position = "none", panel.border = element_rect(color = "black", fill = NA, linewidth = 1)) +
    coord_flip()

  p_main <- data %>%
    ggplot(aes(x = !!x_sym, y = !!y_sym)) +
    geom_hline(yintercept = baseline, linetype = "dashed", color = "black") +
    geom_vline(xintercept = baseline, linetype = "dashed", color = "black") +
    geom_point(aes(fill = !!group_sym, color = !!group_sym), size = 1, alpha = 0.6) +
    stat_ellipse(aes(color = !!group_sym), level = 0.68, linewidth = 0.5, geom = "path") +
    scale_fill_manual(values = palette_mre_profile) +
    scale_color_manual(values = palette_mre_profile) +
    theme_paper(12) +
    theme(legend.position = "none") +
    labs(x = x_label, y = y_label)

  p_right <- data %>%
    ggplot(aes(x = !!group_sym, y = !!y_sym)) +
    geom_hline(yintercept = baseline, linetype = "dashed", color = "black") +
    geom_boxplot(aes(fill = !!group_sym, color = !!group_sym), alpha = 0.6, size = 0.5) +
    scale_fill_manual(values = palette_mre_profile) +
    scale_color_manual(values = palette_mre_profile) +
    theme_void() +
    theme(legend.position = "none", panel.border = element_rect(color = "black", fill = NA, linewidth = 1)) +
    labs(x = NULL, y = NULL)

  p_top + plot_spacer() + p_main + p_right +
    plot_layout(widths = c(4, 1), heights = c(1, 4), guides = "collect")
}

mre <- read.csv("data/raw/mri/MRE_measurements_MRE_space.csv") %>%
  mutate(Sample = paste0(Patient.code, "-", ROI)) %>%
  drop_na()

patient_anno <- read.csv("data/raw/clinical/patient_metadata.csv") %>%
  mutate(PatientCode = gsub("\\.", "-", PatientCode))

mre <- mre %>%
  left_join(patient_anno, by = c("Patient.code" = "PatientCode"))

fit_gabs <- lmer(Stiffness ~ 1 + (1 | Patient.code), data = mre)
fit_y <- lmer(Viscosity ~ 1 + (1 | Patient.code), data = mre)

mre <- mre %>%
  mutate(
    Gabs_resid = resid(fit_gabs),
    Y_resid = resid(fit_y)
  )

icc_gabs <- performance::icc(fit_gabs)
icc_y <- performance::icc(fit_y)

write.csv(mre, file.path(results_dir, "MRE_measurements_with_residuals.csv"), row.names = FALSE)

resid_scaled <- scale(mre[, c("Y_resid", "Gabs_resid")])
resid_scaled_df <- as.data.frame(resid_scaled)

consensus_dir <- file.path(figure_dir, "mre_consensus_cluster")
results <- ConsensusClusterPlus(
  t(resid_scaled),
  maxK = 10,
  reps = 1000,
  clusterAlg = "km",
  distance = "euclidean",
  title = consensus_dir,
  seed = 42,
  plot = "pdf"
)

clustering <- results[[3]][["consensusClass"]]
cluster_profile <- factor(
  clustering,
  levels = c(1, 2, 3),
  labels = c("Soft-Elastic", "Stiff-Elastic", "Soft-Fluidic")
)

consensus_k3 <- results[[3]][["consensusMatrix"]]
consensus_order <- unlist(lapply(levels(cluster_profile), function(profile) {
  profile_index <- which(cluster_profile == profile)

  if (length(profile_index) < 2) {
    return(profile_index)
  }

  profile_hclust <- hclust(as.dist(1 - consensus_k3[profile_index, profile_index]), method = "average")
  profile_index[profile_hclust$order]
}))
consensus_k3 <- consensus_k3[consensus_order, consensus_order]
cluster_profile_ordered <- cluster_profile[consensus_order]

pdf(file.path(consensus_dir, "MRE_k3_consensus_heatmap.pdf"), width = 4.2, height = 4)
draw(
  Heatmap(
    consensus_k3,
    name = "Consensus",
    col = colorRamp2(seq(0, 1, length.out = 9), RColorBrewer::brewer.pal(9, "Greys")),
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    row_split = cluster_profile_ordered,
    column_split = cluster_profile_ordered,
    row_gap = grid::unit(1, "mm"),
    column_gap = grid::unit(1, "mm"),
    show_row_names = FALSE,
    show_column_names = FALSE,
    heatmap_legend_param = list(
      at = c(0, 0.5, 1),
      title_gp = grid::gpar(fontsize = 9),
      labels_gp = grid::gpar(fontsize = 8),
      legend_height = grid::unit(24, "mm")
    ),
    top_annotation = HeatmapAnnotation(
      Profile = cluster_profile_ordered,
      col = list(Profile = palette_mre_profile),
      show_annotation_name = FALSE,
      annotation_legend_param = list(
        title_gp = grid::gpar(fontsize = 9),
        labels_gp = grid::gpar(fontsize = 8)
      )
    ),
    row_title = NULL,
    column_title = NULL,
    border = TRUE,
    rect_gp = grid::gpar(col = NA)
  )
)
dev.off()

pdf(file.path(figure_dir, "MRE_cluster_residual_heatmap.pdf"), width = 4, height = 5)
draw(Heatmap(resid_scaled, row_split = clustering))
dev.off()

nbclust_results <- NbClust(resid_scaled, method = "kmeans", max.nc = 5, index = "all")

df_long <- as.data.frame(nbclust_results$All.index) %>%
  mutate(Clusters = as.numeric(rownames(.))) %>%
  pivot_longer(cols = -Clusters, names_to = "Index", values_to = "Value")

best_df <- as.data.frame(t(nbclust_results$Best.nc)) %>%
  mutate(Index = rownames(.)) %>%
  rename(
    Best_clusters = Number_clusters,
    Best_value = Value_Index
  ) %>%
  select(Index, Best_clusters, Best_value)

df2 <- df_long %>%
  left_join(best_df, by = "Index") %>%
  drop_na() %>%
  filter(Best_clusters != 0)

best_df <- best_df[best_df$Index %in% df2$Index, ]

p_nbclust <- ggplot(df2, aes(x = Clusters, y = Value)) +
  geom_line() +
  geom_point() +
  facet_wrap(~Index, scales = "free_y", ncol = 4) +
  geom_point(
    data = df2 %>% filter(Clusters == Best_clusters),
    aes(x = Clusters, y = Value),
    color = "red",
    size = 2
  ) +
  geom_vline(
    data = best_df,
    aes(xintercept = Best_clusters),
    linetype = "dashed",
    color = "red"
  ) +
  scale_x_continuous(breaks = df2$Clusters) +
  scale_y_continuous(n.breaks = 4) +
  labs(x = "Number of Clusters", y = "Index Value") +
  theme_paper(12) +
  theme(
    strip.background = element_rect(fill = "white"),
    strip.text = element_text(size = 8),
    legend.position = "none"
  )

ggsave(file.path(figure_dir, "MRE_cluster_NbClust.pdf"), p_nbclust, width = 5, height = 5)

mre$cluster_n <- clustering
mre$cluster_name <- factor(
  mre$cluster_n,
  levels = c(1, 2, 3),
  labels = c("Soft-Elastic", "Stiff-Elastic", "Soft-Fluidic")
)

write.csv(mre, file.path(results_dir, "MRE_clusters.csv"), row.names = TRUE)
write.csv(as.data.frame(table(mre$cluster_name)), file.path(results_dir, "MRE_cluster_counts.csv"), row.names = FALSE)

resid_scaled_df$cluster <- factor(mre$cluster_name)

lm_stiff <- lmer(Stiffness ~ 0 + cluster_name + (1 | Patient.code), data = mre)
lm_visc <- lmer(Viscosity ~ 0 + cluster_name + (1 | Patient.code), data = mre)

baseline <- 1
plot_df <- bind_rows(
  extract_emmeans_df(lm_stiff, baseline, "Stiffness"),
  extract_emmeans_df(lm_visc, baseline, "Viscosity")
) %>%
  mutate(
    p_label = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01 ~ "**",
      p.value < 0.05 ~ "*",
      TRUE ~ "ns"
    ),
    property = factor(property, levels = c("Stiffness", "Viscosity"), labels = c("Stiffness", "Fluidity"))
  )

p_emmeans <- ggplot(plot_df, aes(x = property, y = emmean, color = cluster_name, fill = cluster_name)) +
  geom_hline(yintercept = baseline, linetype = "dashed", color = "black") +
  geom_bar(stat = "identity", width = 0.7, alpha = 0.6) +
  geom_errorbar(aes(ymin = emmean - SE, ymax = emmean + SE), width = 0.2) +
  geom_text(aes(label = p_label, y = emmean + SE + 0.2), vjust = 0, size = 5) +
  facet_wrap(~cluster_name, labeller = labeller(cluster_name = function(x) gsub("-", "\n", x))) +
  labs(x = NULL, y = "Estimated Mean", color = "Cluster") +
  theme_paper(12) +
  ylim(0, 2) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.background = element_rect(fill = "transparent", color = NA),
    strip.text = element_text(face = "bold")
  ) +
  scale_color_manual(values = palette_mre_profile) +
  scale_fill_manual(values = palette_mre_profile)

ggsave(file.path(figure_dir, "MRE_cluster_emmeans_barplot.pdf"), p_emmeans, width = 2.85, height = 2.65)

p_resid_scatter <- build_scatter_with_marginals(
  data = resid_scaled_df,
  x_col = "Y_resid",
  y_col = "Gabs_resid",
  group_col = "cluster",
  baseline = 0,
  x_label = "Residual fluidity",
  y_label = "Residual stiffness"
)

ggsave(file.path(figure_dir, "MRE_resid_scatter.pdf"), p_resid_scatter, width = 3, height = 3)

p_norm_scatter <- build_scatter_with_marginals(
  data = mre,
  x_col = "Viscosity",
  y_col = "Stiffness",
  group_col = "cluster_name",
  baseline = 1,
  x_label = "Fluidity",
  y_label = "Stiffness"
)

ggsave(file.path(figure_dir, "MRE_norm_scatter.pdf"), p_norm_scatter, width = 3, height = 3)

mre$cluster_name <- factor(mre$cluster_name, levels = c("Soft-Elastic", "Soft-Fluidic", "Stiff-Elastic"))

long_dat <- mre %>%
  pivot_longer(
    cols = c(Viscosity, Stiffness),
    names_to = "Measure",
    values_to = "Value"
  ) %>%
  mutate(
    Measure = factor(Measure),
    Patient.code = factor(Patient.code)
  )

full_mod <- lmer(
  Value ~ Measure * cluster_name + (1 | Patient.code),
  data = long_dat,
  REML = FALSE
)

null_mod <- lmer(
  Value ~ Measure + (1 | Patient.code),
  data = long_dat,
  REML = FALSE
)

anova_results <- anova(null_mod, full_mod)

model_comparison <- data.frame(
  Model = c("Null Model", "Full Model"),
  Formula = c(
    "Value ~ Measure + (1|Patient.code)",
    "Value ~ Measure * cluster_name + (1|Patient.code)"
  ),
  npar = anova_results$npar,
  AIC = anova_results$AIC,
  BIC = anova_results$BIC,
  logLik = anova_results$logLik,
  Chisq = c(NA, anova_results$Chisq[2]),
  p_value = c(NA, anova_results$`Pr(>Chisq)`[2])
)

write.csv(model_comparison, file.path(results_dir, "MRE_cluster_model_comparison.csv"), row.names = FALSE)

model_comparison_table <- model_comparison %>%
  mutate(
    p_value = ifelse(is.na(p_value), "", ifelse(p_value < 0.001, "< 0.001", round(p_value, 4))),
    across(c(AIC, BIC, logLik), ~round(.x, 2)),
    Chisq = ifelse(is.na(Chisq), "", round(Chisq, 2))
  ) %>%
  gt() %>%
  tab_header(title = "Mixed-Effects Model Comparison") %>%
  cols_label(
    npar = "Parameters",
    logLik = "Log-Likelihood",
    Chisq = "Chi-square",
    p_value = "p-value"
  )

gtsave(model_comparison_table, file.path(figure_dir, "model_comparison.pdf"))
