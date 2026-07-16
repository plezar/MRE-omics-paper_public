library(tidyverse)
library(patchwork)

source("src/plotting.R")

lipid_cluster_input <- "outputs/results/figure_5/lipid_clustering.csv"
gbm_stats_input <- "outputs/results/figure_5/lipid_GBM_MEM_stats_within.rds"
glioma_stats_input <- "outputs/results/figure_5/lipid_Glioma_MEM_stats_within.rds"

figures_dir <- "outputs/figures/figure_5"
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

build_mem_models_summary <- function(stats_within, lipid_annotations, p_thresh = 0.1) {
  stats_within %>%
    filter(group1 == "Soft-Elastic", group2 == "Stiff-Elastic") %>%
    mutate(
      DA = case_when(
        p.value < p_thresh & estimate > 0 ~ 1L,
        p.value < p_thresh & estimate < 0 ~ -1L,
        TRUE ~ 0L
      )
    ) %>%
    left_join(lipid_annotations, by = "name")
}

extract_annotation_abbrev <- function(annotation_values) {
  annotation_values <- as.character(annotation_values)
  abbr <- stringr::str_match(annotation_values, "\\(([^()]*)\\)")[, 2]
  if_else(!is.na(abbr) & abbr != "", abbr, annotation_values)
}

run_directional_ora <- function(mem_models_summary, feature_col, da_direction) {
  empty_tbl <- tibble(feature = character(), LipidRatio = numeric(), Estimate = numeric(),
                      Pval = numeric(), CI_lower = numeric(), CI_upper = numeric())
  colnames(empty_tbl)[colnames(empty_tbl) == "feature"] <- feature_col
  if (!feature_col %in% colnames(mem_models_summary)) return(empty_tbl)

  feature_values <- unique(mem_models_summary[[feature_col]])
  feature_values <- feature_values[!is.na(feature_values)]
  ora_res <- map_dfr(feature_values, function(feature_value) {
    ct <- table(
      factor(mem_models_summary[[feature_col]] == feature_value, levels = c(FALSE, TRUE)),
      factor(mem_models_summary$DA == da_direction, levels = c(FALSE, TRUE))
    )
    if (sum(ct[2, ]) == 0) return(tibble())

    ora_test <- fisher.test(ct, alternative = "greater")
    tibble(feature = feature_value, LipidRatio = ct[2, 2] / sum(ct[2, ]),
           Estimate = unname(as.numeric(ora_test$estimate)), Pval = ora_test$p.value,
           CI_lower = ora_test$conf.int[1], CI_upper = ora_test$conf.int[2])
  })
  if (nrow(ora_res) == 0) return(empty_tbl)
  colnames(ora_res)[colnames(ora_res) == "feature"] <- feature_col
  ora_res
}

plot_ora_bar_panel <- function(ora_res, feature_col, feature_levels, title, fill_color,
                               show_x_axis = FALSE) {
  if (nrow(ora_res) == 0) {
    return(ggplot() + theme_void() + annotate("text", x = 0, y = 0, label = "No enriched terms"))
  }
  plot_data <- ora_res %>%
    filter(.data[[feature_col]] %in% feature_levels) %>%
    mutate(
      term = factor(.data[[feature_col]], levels = feature_levels),
      significant = Pval < 0.1,
      display_ratio = if_else(LipidRatio == 0, 0.006, LipidRatio)
    )

  ggplot(plot_data, aes(x = display_ratio, y = term, fill = significant)) +
    geom_col(color = "black", width = 0.7) +
    scale_fill_manual(values = c(`TRUE` = fill_color, `FALSE` = "white"), guide = "none") +
    geom_text(aes(label = if_else(significant, "*", "")), hjust = -0.35, size = 5) +
    coord_cartesian(xlim = c(0, 0.3), clip = "off") +
    scale_x_continuous(breaks = seq(0, 0.3, 0.1), expand = expansion(mult = c(0, 0.1))) +
    labs(title = title, x = if (show_x_axis) "Lipid ratio" else NULL, y = NULL) +
    theme_paper(15) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.4),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.x = if (show_x_axis) element_text() else element_blank(),
      axis.ticks.x = element_line(),
      plot.margin = margin(5.5, 16, 5.5, 5.5)
    )
}

save_enrichment_plot <- function(glioma_stats, gbm_stats, lipid_annotations, p_thresh = 0.1) {
  make_ora_results <- function(stats_within, direction) {
    mem_models_summary <- build_mem_models_summary(stats_within, lipid_annotations, p_thresh) %>%
      mutate(Category_plot = extract_annotation_abbrev(Category), Class_plot = extract_annotation_abbrev(Class))
    list(
      category = run_directional_ora(mem_models_summary, "Category_plot", direction),
      class = run_directional_ora(mem_models_summary, "Class_plot", direction),
      cluster = run_directional_ora(mem_models_summary, "lipid_cluster", direction) %>%
        mutate(lipid_cluster = stringr::str_remove(as.character(lipid_cluster), "^Cluster\\s+"))
    )
  }

  idhmut <- make_ora_results(glioma_stats, 1L)
  idhwt <- make_ora_results(gbm_stats, -1L)
  idhmut_color <- palette_mre_profile[["Soft-Elastic"]]
  idhwt_color <- palette_mre_profile[["Stiff-Elastic"]]
  make_feature_levels <- function(idhmut_res, idhwt_res, feature_col) {
    combined_res <- bind_rows(idhmut_res, idhwt_res)
    max_ratios <- tapply(combined_res$LipidRatio, combined_res[[feature_col]], max)
    names(sort(max_ratios[max_ratios > 0]))
  }
  category_levels <- make_feature_levels(idhmut$category, idhwt$category, "Category_plot")
  class_levels <- make_feature_levels(idhmut$class, idhwt$class, "Class_plot")
  cluster_levels <- make_feature_levels(idhmut$cluster, idhwt$cluster, "lipid_cluster")

  p_combined <- (
    plot_ora_bar_panel(idhwt$category, "Category_plot", category_levels, NULL, idhwt_color) +
      plot_ora_bar_panel(idhmut$category, "Category_plot", category_levels, NULL, idhmut_color) +
      plot_ora_bar_panel(idhwt$class, "Class_plot", class_levels, NULL, idhwt_color) +
      plot_ora_bar_panel(idhmut$class, "Class_plot", class_levels, NULL, idhmut_color) +
      plot_ora_bar_panel(idhwt$cluster, "lipid_cluster", cluster_levels, NULL, idhwt_color,
                         show_x_axis = TRUE) +
      plot_ora_bar_panel(idhmut$cluster, "lipid_cluster", cluster_levels, NULL, idhmut_color,
                         show_x_axis = TRUE)
  ) + plot_layout(
    ncol = 2,
    heights = c(length(category_levels), length(class_levels), length(cluster_levels))
  )

  ggsave(file.path(figures_dir, "lipid_mem_enrichment.pdf"), p_combined,
         width = 7, height = 6, dpi = 700)
}

lipid_ftr_anno_tbl <- read.csv(lipid_cluster_input, row.names = 1, check.names = FALSE) %>%
  rownames_to_column("name")

save_enrichment_plot(readRDS(glioma_stats_input), readRDS(gbm_stats_input), lipid_ftr_anno_tbl)

cat("Wrote enrichment plot to:", figures_dir, "\n")
