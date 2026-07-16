library(tidyverse)
library(circlize)
library(ComplexHeatmap)

source("src/plotting.R")

lipid_input <- "data/raw/lipidomics/Lipids_Normalized.csv"
lipid_annotation_input <- "data/raw/lipidomics/Lipidomics_Annotation_minimal.csv"
idhwt_celltype_input <- "outputs/results/bayesprism_idhwt_fractions_type_long.csv"
idhmut_celltype_input <- "outputs/results/bayesprism_idhmut_fractions_type_long.csv"
mre_cluster_input <- "outputs/results/figure_2/MRE_clusters.csv"
abnormality_input <- "outputs/results/figure_5/lipidomic_abnormality_spearman.csv"
heatmap_output <- "outputs/figures/figure_5/lipid_celltype_heatmap.pdf"
celltype_lm_output <- "outputs/results/figure_5/idhwt_celltype_abnormality_lm.csv"
celltype_lm_plot_output <- "outputs/figures/figure_5/idhwt_celltype_abnormality_lm.pdf"

dir.create(dirname(heatmap_output), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(celltype_lm_output), recursive = TRUE, showWarnings = FALSE)

lipids_to_plot <- c("GalCer 36:1", "SM 41:1", "PE P-36:2")
cell_types_to_plot <- c("Glioma", "OL")
cell_types_to_model <- c("OL", "Glioma")

lipid_df <- read.csv(lipid_input, check.names = FALSE)
colnames(lipid_df)[1] <- "Lipid"
lipid_df <- lipid_df[-1, , drop = FALSE]

lipid_sample_ids <- gsub("_", "-", colnames(lipid_df)[-1])
colnames(lipid_df)[-1] <- lipid_sample_ids

lipid_mat <- lipid_df %>%
  filter(Lipid %in% lipids_to_plot) %>%
  column_to_rownames("Lipid") %>%
  mutate(across(everything(), as.numeric)) %>%
  as.matrix()

stopifnot(length(intersect(rownames(lipid_mat), lipids_to_plot)) == length(lipids_to_plot))
lipid_mat <- lipid_mat[lipids_to_plot, , drop = FALSE]

lipid_sample_anno <- read.csv(lipid_annotation_input, check.names = FALSE)
colnames(lipid_sample_anno)[1] <- "Sample"
lipid_sample_anno$Sample <- gsub("_", "-", lipid_sample_anno$Sample)
rownames(lipid_sample_anno) <- lipid_sample_anno$Sample

celltype_df <- bind_rows(
  read.csv(idhwt_celltype_input, check.names = FALSE),
  read.csv(idhmut_celltype_input, check.names = FALSE)
) %>%
  filter(name %in% c(cell_types_to_plot, cell_types_to_model)) %>%
  distinct(Patient.Code, cluster_name, name, .keep_all = TRUE) %>%
  pivot_wider(names_from = name, values_from = value)

mre_cluster_df <- read.csv(mre_cluster_input, check.names = FALSE)
mre_cluster_df <- mre_cluster_df[, c("Sample", "Patient.code", "cluster_name")]
mre_cluster_df <- distinct(mre_cluster_df, Sample, .keep_all = TRUE)
rownames(mre_cluster_df) <- mre_cluster_df$Sample

abnormality_df <- read.csv(abnormality_input, check.names = FALSE)
rownames(abnormality_df) <- gsub("_", "-", abnormality_df$Sample)
abnormality_df$Sample <- NULL
abnormality_df[] <- lapply(abnormality_df, as.numeric)

all_samples <- colnames(lipid_mat)
all_samples <- all_samples[all_samples %in% rownames(lipid_sample_anno)]

stopifnot(length(all_samples) > 0)

lipid_mat <- lipid_mat[, all_samples, drop = FALSE]
lipid_sample_anno <- lipid_sample_anno[all_samples, , drop = FALSE]
lipid_sample_anno$cluster_name <- mre_cluster_df[all_samples, "cluster_name"]
lipid_sample_anno$Patient.code <- mre_cluster_df[all_samples, "Patient.code"]

celltype_values <- lipid_sample_anno %>%
  select(Sample, Patient.Code = Patient.code, cluster_name) %>%
  left_join(celltype_df, by = c("Patient.Code", "cluster_name")) %>%
  column_to_rownames("Sample")
celltype_mat <- t(as.matrix(celltype_values[, cell_types_to_plot, drop = FALSE]))
rownames(celltype_mat)[rownames(celltype_mat) == "Glioma"] <- "Malignant"
rownames(celltype_mat)[rownames(celltype_mat) == "OL"] <- "Oligo"

abnormality_mat <- matrix(
  NA_real_,
  nrow = length(all_samples),
  ncol = ncol(abnormality_df),
  dimnames = list(all_samples, colnames(abnormality_df))
)
abnormality_overlap <- intersect(all_samples, rownames(abnormality_df))
abnormality_mat[abnormality_overlap, ] <- as.matrix(abnormality_df[abnormality_overlap, , drop = FALSE])
colnames(abnormality_mat) <- dplyr::recode(
  colnames(abnormality_mat),
  "Cortical gray matter" = "CGM",
  "Allocortical / limbic gray matter" = "ALGM",
  "Deep gray matter" = "DGM",
  "White matter" = "WM"
)

sample_order <- order(lipid_mat["GalCer 36:1", ], decreasing = TRUE, na.last = TRUE)

all_samples <- all_samples[sample_order]
lipid_mat <- lipid_mat[, all_samples, drop = FALSE]
celltype_mat <- celltype_mat[, all_samples, drop = FALSE]
lipid_sample_anno <- lipid_sample_anno[all_samples, , drop = FALSE]
abnormality_mat <- abnormality_mat[all_samples, , drop = FALSE]

lipid_mat <- log1p(lipid_mat)
lipid_mat <- t(scale(t(lipid_mat)))

lipid_mat[is.na(lipid_mat)] <- 0

tumor_type <- factor(
  lipid_sample_anno$Tumortype,
  levels = c("GBM", "IDH_glioma"),
  labels = c("IDHwt", "IDHmut")
)

idhwt_celltype_lm <- bind_cols(
  tibble(
    Sample = all_samples,
    tumor_type = tumor_type,
    Oligo = celltype_values[all_samples, "OL"],
    Malignant = celltype_values[all_samples, "Glioma"]
  ),
  as_tibble(abnormality_mat)
) %>%
  filter(tumor_type == "IDHwt") %>%
  pivot_longer(
    cols = c(Oligo, Malignant),
    names_to = "cell_type",
    values_to = "cell_fraction"
  ) %>%
  pivot_longer(
    cols = -c(Sample, tumor_type, cell_type, cell_fraction),
    names_to = "reference_region",
    values_to = "lipidomic_abnormality"
  ) %>%
  drop_na(cell_fraction, lipidomic_abnormality) %>%
  group_by(cell_type, reference_region) %>%
  group_modify(~ {
    model <- lm(cell_fraction ~ lipidomic_abnormality, data = .x)
    model_summary <- summary(model)
    slope_stats <- coef(model_summary)["lipidomic_abnormality", ]

    tibble(
      n = nrow(.x),
      slope = slope_stats["Estimate"],
      std_error = slope_stats["Std. Error"],
      statistic = slope_stats["t value"],
      p_value = slope_stats["Pr(>|t|)"],
      r_squared = model_summary$r.squared
    )
  }) %>%
  ungroup() %>%
  mutate(
    cell_type = factor(cell_type, levels = c("Oligo", "Malignant")),
    reference_region = factor(reference_region, levels = c("CGM", "ALGM", "DGM", "WM")),
    p_value_fdr = p.adjust(p_value, method = "BH")
  ) %>%
  arrange(cell_type, reference_region)
write.csv(idhwt_celltype_lm, celltype_lm_output, row.names = FALSE, quote = FALSE)

wm_celltype_lm <- idhwt_celltype_lm %>%
  filter(reference_region == "WM") %>%
  mutate(
    significance = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ "ns"
    ),
    significance_y = slope + std_error - 0.05
  )

celltype_lm_plot <- ggplot(
  wm_celltype_lm,
  aes(x = cell_type, y = slope)
) +
  geom_errorbar(aes(ymin = slope - std_error, ymax = slope + std_error), width = 0.15) +
  geom_point(size = 2.5) +
  geom_text(aes(y = significance_y, label = significance), vjust = 0, size = 5) +
  geom_hline(yintercept = 0, lty = "dashed", alpha = 0.5) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  labs(
    x = NULL,
    y = "Effect size",
  ) +
  theme_paper(12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(celltype_lm_plot_output, celltype_lm_plot, width = 1.3, height = 2.2)

for (type in levels(tumor_type)) {
  samples <- tumor_type == type
  celltype_mat[, samples] <- t(scale(t(celltype_mat[, samples, drop = FALSE])))
}

mre_cluster <- factor(
  lipid_sample_anno$cluster_name,
  levels = c("Soft-Elastic", "Soft-Fluidic", "Stiff-Elastic")
)

top_anno <- HeatmapAnnotation(
  Abnormality = mre_cluster,
  col = list(
    Abnormality = palette_mre_profile[names(palette_mre_profile) %in% levels(mre_cluster)]
  ),
  annotation_name_gp = gpar(fontsize = 7.5, fontface = "bold"),
  simple_anno_size = unit(3, "mm"),
  show_annotation_name = TRUE,
  na_col = "grey80"
)

lipid_colors <- colorRamp2(
  seq(-1.5, 1.5, length.out = 256),
  viridis::cividis(256)
)

celltype_colors <- colorRamp2(
  seq(-1.5, 1.5, length.out = 256),
  viridis::cividis(256)
)

draw_na_cross <- function(mat) {
  function(j, i, x, y, width, height, fill) {
    if (is.na(mat[i, j])) {
      grid.lines(
        x = unit.c(x - width * 0.35, x + width * 0.35),
        y = unit.c(y - height * 0.35, y + height * 0.35),
        gp = gpar(col = "grey35", lwd = 1)
      )
      grid.lines(
        x = unit.c(x - width * 0.35, x + width * 0.35),
        y = unit.c(y + height * 0.35, y - height * 0.35),
        gp = gpar(col = "grey35", lwd = 1)
      )
    }
  }
}

ht_lipid <- Heatmap(
  lipid_mat,
  name = "Lipid z-score",
  col = lipid_colors,
  #top_annotation = top_anno,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_dend = FALSE,
  show_column_dend = FALSE,
  column_split = tumor_type,
  column_gap = unit(0.55, "mm"),
  row_names_gp = gpar(fontsize = 7.5),
  show_column_names = FALSE,
  border = TRUE,
  rect_gp = gpar(col = "white", lwd = 0.4),
  na_col = "grey80",
  cell_fun = draw_na_cross(lipid_mat),
  heatmap_legend_param = list(
    at = c(-2, 0, 2),
    direction = "horizontal",
    legend_width = unit(24, "mm")
  )
)

wm_abnormality_mat <- t(scale(
  abnormality_mat[, "WM", drop = FALSE],
  center = TRUE,
  scale = FALSE
))
ht_wm_abnormality <- Heatmap(
  wm_abnormality_mat,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_dend = FALSE,
  show_column_dend = FALSE,
  show_column_names = FALSE,
  row_names_side = "right",
  row_names_gp = gpar(fontsize = 7.5),
  column_split = tumor_type,
  column_gap = unit(0.55, "mm"),
  height = unit(4, "mm"),
  rect_gp = gpar(col = "white", lwd = 0.4),
  col = colorRamp2(
    c(0, 0.1),
    c("white", "black")
  ),
  na_col = "white",
  name = "Rank dist.",
  border = TRUE,
  heatmap_legend_param = list(
    at = c(0, 0.1),
    direction = "horizontal",
    legend_width = unit(24, "mm")
  )
)

ht_celltype <- Heatmap(
  celltype_mat,
  name = "Cell type z-score",
  col = celltype_colors,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_dend = FALSE,
  show_column_dend = FALSE,
  show_column_names = FALSE,
  column_split = tumor_type,
  column_gap = unit(0.55, "mm"),
  row_names_gp = gpar(fontsize = 7.5),
  column_names_gp = gpar(fontsize = 8),
  column_names_rot = 90,
  border = TRUE,
  rect_gp = gpar(col = "white", lwd = 0.4),
  na_col = "grey80",
  cell_fun = draw_na_cross(celltype_mat),
  heatmap_legend_param = list(
    at = c(-2, 0, 2),
    direction = "horizontal",
    legend_width = unit(24, "mm")
  )
)

pdf(heatmap_output, width = 4.2, height = 2.2)
draw(
  ht_lipid %v% ht_wm_abnormality %v% ht_celltype,
  heatmap_legend_side = "bottom",
  annotation_legend_side = "bottom",
  padding = unit(c(4, 4, 4, 4), "mm")
)
dev.off()
