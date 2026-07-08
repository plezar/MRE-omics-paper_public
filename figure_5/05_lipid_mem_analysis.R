library(tidyverse)
library(edgeR)
library(patchwork)

source("src/plotting.R")
source("src/MEM_cluster_comparisons.R")

lipidomic_input <- "data/raw/lipidomics/Lipids_Normalized.csv"
annotation_input <- "data/raw/lipidomics/Lipidomics_Annotation_minimal.csv"
cluster_input <- "outputs/results/figure_2/MRE_clusters.csv"
lipid_cluster_input <- "outputs/results/figure_5/lipid_clustering.csv"

figures_dir <- "outputs/figures/figure_5"
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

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

lipid_ftr_anno <- read.csv(lipid_cluster_input, row.names = 1, check.names = FALSE)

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

build_enrichment_feature_levels <- function(lipid_annotations) {
  class_levels <- lipid_annotations %>%
    pull(Class) %>%
    extract_annotation_abbrev() %>%
    as.character() %>%
    na.omit() %>%
    unique() %>%
    sort()

  category_levels <- lipid_annotations %>%
    pull(Category) %>%
    extract_annotation_abbrev() %>%
    na.omit() %>%
    unique() %>%
    sort()

  cluster_vals_raw <- lipid_annotations %>%
    pull(lipid_cluster) %>%
    as.character() %>%
    na.omit() %>%
    unique()

  cluster_vals_num <- suppressWarnings(as.numeric(cluster_vals_raw))
  cluster_levels <- if (all(!is.na(cluster_vals_num))) {
    as.character(sort(cluster_vals_num))
  } else {
    stringr::str_remove(sort(cluster_vals_raw), "^Cluster\\s+")
  }

  list(
    Category_plot = category_levels,
    Class_plot = class_levels,
    lipid_cluster = cluster_levels
  )
}

run_directional_ora <- function(mem_models_summary, feature_col, da_direction) {
  empty_tbl <- tibble(
    feature = character(),
    LipidRatio = numeric(),
    Estimate = numeric(),
    Pval = numeric(),
    CI_lower = numeric(),
    CI_upper = numeric()
  )
  colnames(empty_tbl)[colnames(empty_tbl) == "feature"] <- feature_col

  if (!feature_col %in% colnames(mem_models_summary)) {
    return(empty_tbl)
  }

  feature_values <- unique(mem_models_summary[[feature_col]])
  feature_values <- feature_values[!is.na(feature_values)]

  ora_res <- map_dfr(feature_values, function(feature_value) {
    ct <- table(
      factor(mem_models_summary[[feature_col]] == feature_value, levels = c(FALSE, TRUE)),
      factor(mem_models_summary$DA == da_direction, levels = c(FALSE, TRUE))
    )

    if (sum(ct[2, ]) == 0) {
      return(tibble())
    }

    ora_test <- fisher.test(ct, alternative = "greater")
    tibble(
      feature = feature_value,
      LipidRatio = ct[2, 2] / sum(ct[2, ]),
      Estimate = unname(as.numeric(ora_test$estimate)),
      Pval = ora_test$p.value,
      CI_lower = ora_test$conf.int[1],
      CI_upper = ora_test$conf.int[2]
    )
  })

  if (nrow(ora_res) == 0) {
    return(empty_tbl)
  }

  colnames(ora_res)[colnames(ora_res) == "feature"] <- feature_col
  ora_res
}

plot_ora_panel <- function(ora_res,
                           feature_col,
                           feature_levels = NULL,
                           x_label = NULL,
                           show_legend = FALSE,
                           rotate_x = FALSE,
                           horizontal = FALSE,
                           hide_value_axis = FALSE,
                           fill_color = "red") {
  if (nrow(ora_res) == 0) {
    return(
      ggplot() +
        theme_void() +
        annotate("text", x = 0, y = 0, label = "No enriched terms")
    )
  }

  if (!is.null(feature_levels)) {
    ora_res[[feature_col]] <- factor(ora_res[[feature_col]], levels = feature_levels)
  }

  plot_data <- ora_res %>% mutate(logP = -log10(Pval))

  p <- ggplot(
    plot_data,
    if (horizontal) {
      aes(x = .data[[feature_col]], y = LipidRatio)
    } else {
      aes(x = LipidRatio, y = .data[[feature_col]])
    }
  ) +
    geom_point(aes(size = logP, fill = LipidRatio), color = "black", shape = 21) +
    scale_fill_gradient(low = "white", high = fill_color, limits = c(0, 0.25)) +
    scale_size_continuous(range = c(0.5, 4), limits = c(0, 7.5)) +
    labs(
      x = if (horizontal) NULL else x_label,
      y = if (horizontal) x_label else NULL,
      size = expression(-log[10](P)),
      fill = "Lipid Ratio"
    ) +
    theme_paper(14)

  if (horizontal) {
    p +
      ylim(0, 0.3) +
      theme(
        panel.grid.major.x = element_line(color = "grey80"),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        panel.grid = element_blank(),
        legend.position = if_else(show_legend, "right", "none"),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        axis.ticks.x = element_line(),
        axis.title.y = if (hide_value_axis) element_blank() else element_text(),
        axis.text.y = if (hide_value_axis) element_blank() else element_text(),
        axis.ticks.y = if (hide_value_axis) element_blank() else element_line()
      )
  } else {
    p +
      xlim(0, 0.3) +
      theme(
        panel.grid.major.y = element_line(color = "grey80"),
        panel.grid.minor.y = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid = element_blank(),
        legend.position = if_else(show_legend, "right", "none"),
        axis.text.x = if (rotate_x) element_text(angle = 90, hjust = 1, vjust = 0.5) else element_blank(),
        axis.text.y.right = element_text(),
        axis.ticks.y.right = element_line(),
        axis.text.y.left = element_blank(),
        axis.ticks.y.left = element_blank(),
        axis.title.y.right = element_text()
      ) +
      scale_y_discrete(position = "right")
  }
}

save_enrichment_plots <- function(stats_within,
                                  lipid_annotations,
                                  output_prefix,
                                  p_thresh = 0.1,
                                  width = 5.1,
                                  height = 1.75) {
  mem_models_summary <- build_mem_models_summary(
    stats_within = stats_within,
    lipid_annotations = lipid_annotations,
    p_thresh = p_thresh
  ) %>%
    mutate(
      Category_plot = extract_annotation_abbrev(Category),
      Class_plot = extract_annotation_abbrev(Class)
    )

  feature_levels <- build_enrichment_feature_levels(lipid_annotations)
  fill_color_map <- c(
    "idhmut_glioma" = palette_mre_profile[["Soft-Elastic"]],
    "idhwt_gbm" = palette_mre_profile[["Stiff-Elastic"]]
  )
  fill_color <- if (output_prefix %in% names(fill_color_map)) {
    fill_color_map[[output_prefix]]
  } else {
    "red"
  }

  direction_map <- c(UP = 1L, DOWN = -1L)
  for (direction_name in names(direction_map)) {
    if (
      (output_prefix == "idhmut_glioma" && direction_name == "DOWN") ||
        (output_prefix == "idhwt_gbm" && direction_name == "UP")
    ) {
      next
    }

    da_direction <- direction_map[[direction_name]]
    horizontal_plot <- (output_prefix == "idhmut_glioma" && direction_name == "UP") ||
      (output_prefix == "idhwt_gbm" && direction_name == "DOWN")

    ora_category <- run_directional_ora(mem_models_summary, "Category_plot", da_direction)
    ora_class <- run_directional_ora(mem_models_summary, "Class_plot", da_direction)
    ora_cluster <- run_directional_ora(mem_models_summary, "lipid_cluster", da_direction) %>%
      mutate(lipid_cluster = stringr::str_remove(as.character(lipid_cluster), "^Cluster\\s+"))

    p_category <- plot_ora_panel(
      ora_category,
      "Category_plot",
      feature_levels = feature_levels$Category_plot,
      show_legend = TRUE,
      horizontal = horizontal_plot,
      fill_color = fill_color
    )
    p_class <- plot_ora_panel(
      ora_class,
      "Class_plot",
      feature_levels = feature_levels$Class_plot,
      show_legend = TRUE,
      horizontal = horizontal_plot,
      fill_color = fill_color
    )
    p_cluster <- plot_ora_panel(
      ora_cluster,
      "lipid_cluster",
      feature_levels = feature_levels$lipid_cluster,
      x_label = "Lipid Ratio",
      rotate_x = TRUE,
      show_legend = TRUE,
      horizontal = horizontal_plot,
      hide_value_axis = horizontal_plot,
      fill_color = fill_color
    )

    if (horizontal_plot) {
      p_category <- p_category + theme(
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank()
      )
    }

    p_combined <- if (horizontal_plot) {
      p_class + p_category + p_cluster +
        plot_layout(nrow = 1, widths = c(0.6, 0.25, 0.2), guides = "collect") &
        theme(legend.position = "right")
    } else {
      p_class + p_category + p_cluster +
        plot_layout(ncol = 1, heights = c(0.6, 0.25, 0.2), guides = "collect") &
        theme(legend.position = "right")
    }

    ggsave(
      file.path(figures_dir, paste0(output_prefix, "_enrichment_", tolower(direction_name), ".pdf")),
      p_combined,
      width = width,
      height = height,
      dpi = 700
    )
  }
}

lipid_ftr_anno_tbl <- lipid_ftr_anno %>%
  rownames_to_column("name")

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
  width = 6,
  height = 2.5,
  facet_ncol = 9,
  p_thresh = 0.05
)

save_enrichment_plots(
  stats_within = glioma_analysis$all$stats_within,
  lipid_annotations = lipid_ftr_anno_tbl,
  output_prefix = "idhmut_glioma",
  p_thresh = 0.1,
  width = 5.1,
  height = 1.85
)

save_enrichment_plots(
  stats_within = gbm_analysis$all$stats_within,
  lipid_annotations = lipid_ftr_anno_tbl,
  output_prefix = "idhwt_gbm",
  p_thresh = 0.1,
  width = 5.1,
  height = 1.85
)

cat("Wrote MEM plots to:", figures_dir, "\n")
cat("GBM significant lipids:", length(gbm_analysis$sig_features), "\n")
cat("Glioma significant lipids:", length(glioma_analysis$sig_features), "\n")
