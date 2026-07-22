library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(DESeq2)
library(org.Hs.eg.db)

cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd_args, value = TRUE)
if (length(file_arg) > 0) {
  script_path <- normalizePath(sub("^--file=", "", file_arg[[1]]), mustWork = TRUE)
} else if (!is.null(sys.frames()[[1]]$ofile)) {
  script_path <- normalizePath(sys.frames()[[1]]$ofile, mustWork = TRUE)
} else {
  stop("Unable to determine script path.")
}
repo_root <- normalizePath(file.path(dirname(script_path), "..", ".."), mustWork = TRUE)
source(file.path(repo_root, "src", "plotting.R"))
figure_output_dir <- file.path(repo_root, "outputs", "figures", "figure_6")
dir.create(figure_output_dir, recursive = TRUE, showWarnings = FALSE)

# Plot of LMM R2 ========
lmm_eval <- read.csv(
  file.path(repo_root, "data", "intermediate", "figure_6", "pathway_lmm_summary.csv")
)

lmm_eval <- lmm_eval %>%
  filter(model_name == "stiffness_viscosity") %>%
  arrange(desc(marginal_r2))

lmm_bar_df <- lmm_eval %>%
  slice_head(n = 10) %>%
  mutate(
    label = stringr::str_replace_all(pathway, "_", " "),
    label = stringr::str_remove(label, "^REACTOME "),
    label = stringr::str_trunc(label, width = 46, side = "right", ellipsis = "..."),
    label = forcats::fct_reorder(label, marginal_r2)
  )

max_r2 <- max(lmm_bar_df$marginal_r2, na.rm = TRUE)
x_off <- 0.02 * max_r2

p <- ggplot(lmm_bar_df, aes(x = marginal_r2, y = label, fill = marginal_r2)) +
  geom_col(width = 0.8, color = "black") +
  geom_text(
    data = lmm_bar_df,
    aes(x = marginal_r2 + x_off, y = label, label = label),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 0,
    nudge_y = -0.1,
    size = 3
  ) +
  scale_fill_gradient(
    low = palette_mre_profile_low[["Soft-Fluidic"]],
    high = palette_mre_profile_high[["Soft-Fluidic"]],
    labels = scales::label_number(accuracy = 0.01),
    name = expression("Marginal " * R^2)
  ) +
  scale_x_continuous(
    breaks = pretty(c(0, max_r2), n = 3),
    labels = scales::label_number(accuracy = 0.01),
    expand = expansion(mult = c(0.02, 1.5)),
    limits = c(0, 1.35 * max_r2)
  ) +
  labs(x = "Marginal R²", y = NULL) +
  coord_cartesian(clip = "off") +
  theme_paper(12) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    legend.position = "right",
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    legend.key.height = grid::unit(7.5, "pt")
  )

ggsave(
  filename = file.path(repo_root, "outputs", "figures", "figure_6", "lmm_plot.pdf"),
  plot = p,
  width = 6.05,
  height = 3,
  units = "in",
  dpi = 300
)

lmm_fixed_effect_df <- lmm_bar_df %>%
  dplyr::select(label, stiffness_estimate, stiffness_std_error, viscosity_estimate, viscosity_std_error) %>%
  tidyr::pivot_longer(
    cols = -label,
    names_to = c("predictor", ".value"),
    names_pattern = "(stiffness|viscosity)_(estimate|std_error)"
  ) %>%
  mutate(
    predictor = recode(
      predictor,
      stiffness = "Stiffness",
      viscosity = "Viscosity"
    ),
    y = as.numeric(label) + if_else(predictor == "Stiffness", 0.14, -0.14)
  )

effect_limit <- max(
  abs(lmm_fixed_effect_df$estimate - lmm_fixed_effect_df$std_error),
  abs(lmm_fixed_effect_df$estimate + lmm_fixed_effect_df$std_error),
  na.rm = TRUE
)
effect_label_x <- 1.15 * effect_limit

lmm_fixed_effect_plot <- ggplot(
  lmm_fixed_effect_df,
  aes(x = estimate, y = y, color = predictor)
) +
  geom_vline(xintercept = 0, color = "grey50", lty = 2, linewidth = 0.4) +
  geom_segment(
    aes(x = estimate - std_error, xend = estimate + std_error, yend = y),
    linewidth = 0.7
  ) +
  geom_point(size = 2.3) +
  geom_text(
    data = lmm_bar_df,
    aes(x = effect_label_x, y = as.numeric(label), label = label),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 0,
    nudge_y = -0.1,
    size = 3
  ) +
  scale_color_manual(
    values = c("Stiffness" = "black", "Viscosity" = "grey50"),
    name = NULL
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0.1, 2.4)),
    limits = c(-1.15 * effect_limit, effect_label_x)
  ) +
  scale_y_continuous(breaks = seq_along(levels(lmm_bar_df$label)), labels = NULL) +
  labs(x = "Standardized fixed effect", y = NULL) +
  coord_cartesian(clip = "off") +
  theme_paper(12) +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    legend.position = "right",
    legend.text = element_text(size = 9)
  )

ggsave(
  filename = file.path(repo_root, "outputs", "figures", "figure_6", "lmm_fixed_effects.pdf"),
  plot = lmm_fixed_effect_plot,
  width = 6.05,
  height = 3,
  units = "in",
  dpi = 300
)

writeLines(
  paste0(head(lmm_eval, 10)$pathway, ".csv"),
  file.path(repo_root, "data", "intermediate", "figure_6", "candidate_pathways.csv")
)


# Scatter plot ========

#pathway_name <- "REACTOME_ELECTRIC_TRANSMISSION_ACROSS_GAP_JUNCTIONS"
pathway_name <- "REACTOME_CDH11_HOMOTYPIC_AND_HETEROTYPIC_INTERACTIONS"
heatmap_output <- file.path(figure_output_dir, paste0(pathway_name, "_signature_heatmap.pdf"))
scatter_output <- file.path(figure_output_dir, paste0(pathway_name, "_lmm_scatter.pdf"))
fa_adc_scatter_output <- file.path(figure_output_dir, paste0(pathway_name, "_fa_adc_lmm_scatter.pdf"))
shared_scatter_output <- file.path(figure_output_dir, paste0(pathway_name, "_shared_lmm_scatter.pdf"))
fa_adc_shared_scatter_output <- file.path(figure_output_dir, paste0(pathway_name, "_fa_adc_shared_lmm_scatter.pdf"))
fixed_effect_output <- file.path(figure_output_dir, paste0(pathway_name, "_lmm_fixed_effects.pdf"))
fa_adc_fixed_effect_output <- file.path(figure_output_dir, paste0(pathway_name, "_fa_adc_lmm_fixed_effects.pdf"))

sample_meta <- read.csv(
  file.path(repo_root, "data", "intermediate", "figure_6", "teacher_model_train_data.csv"),
  check.names = FALSE
) %>%
  dplyr::select(
    SampleCode,
    PatientCode,
    IDH.status,
    Stiffness,
    Viscosity,
    FA = FA_wmnorm_mean_trimmean3d,
    ADC = ADC_wmnorm_mean_trimmean3d
  ) %>%
  distinct()

score_df <- read.csv(
  file.path(repo_root, "data", "intermediate", "figure_6", "response", paste0(pathway_name, ".csv")),
  check.names = FALSE
) %>%
  left_join(sample_meta, by = "SampleCode") %>%
  drop_na(response, Stiffness, Viscosity) %>%
  arrange(PatientCode, desc(response), SampleCode)

if (!requireNamespace("lme4", quietly = TRUE)) {
  stop("Package `lme4` is required to draw patient-level LMM effect plots.")
}

scale_numeric <- function(x) {
  x_mean <- mean(x)
  x_sd <- stats::sd(x)

  if (is.na(x_sd) || x_sd == 0) {
    return(rep(0, length(x)))
  }

  (x - x_mean) / x_sd
}

remove_facet_strips <- function(plot) {
  plot_grob <- ggplotGrob(plot)
  strip_index <- grep("^strip-", plot_grob$layout$name)

  if (length(strip_index) == 0) {
    return(plot_grob)
  }

  strip_names <- plot_grob$layout$name[strip_index]
  strip_rows <- unique(plot_grob$layout$t[strip_index[grepl("^strip-[tb]", strip_names)]])
  strip_cols <- unique(plot_grob$layout$l[strip_index[grepl("^strip-[lr]", strip_names)]])
  plot_grob$grobs[strip_index] <- rep(list(grid::nullGrob()), length(strip_index))

  if (length(strip_rows) > 0) {
    plot_grob$heights[strip_rows] <- grid::unit(0, "pt")
  }

  if (length(strip_cols) > 0) {
    plot_grob$widths[strip_cols] <- grid::unit(0, "pt")
  }

  plot_grob
}

prep_lmm_scatter_data <- function(score_df, predictor_cols, predictor_labels) {
  if (length(predictor_cols) != 2 || length(predictor_labels) != 2) {
    stop("Expected exactly two predictors for scatter plot.")
  }

  plot_df <- score_df %>%
    drop_na(response, all_of(predictor_cols)) %>%
    arrange(PatientCode, desc(response), SampleCode)

  response_mean <- mean(plot_df$response)
  response_sd <- stats::sd(plot_df$response)

  if (is.na(response_sd) || response_sd == 0) {
    stop("Response has zero variance for scatterplot: ", pathway_name)
  }

  predictor_info <- tibble(
    predictor_col = predictor_cols,
    predictor_label = predictor_labels,
    scaled_term = c("predictor_1_scaled", "predictor_2_scaled"),
    min_col = c("predictor_1_min", "predictor_2_min"),
    max_col = c("predictor_1_max", "predictor_2_max")
  ) %>%
    mutate(
      predictor_mean = purrr::map_dbl(predictor_col, ~ mean(plot_df[[.x]])),
      predictor_sd = purrr::map_dbl(predictor_col, ~ stats::sd(plot_df[[.x]]))
    )

  bad_predictors <- predictor_info %>%
    filter(is.na(predictor_sd) | predictor_sd == 0) %>%
    pull(predictor_label)

  if (length(bad_predictors) > 0) {
    stop(
      "Predictor has zero variance for scatterplot: ",
      paste(bad_predictors, collapse = ", ")
    )
  }

  model_df <- plot_df %>%
    mutate(
      response_scaled = scale_numeric(response),
      predictor_1_scaled = scale_numeric(.data[[predictor_cols[[1]]]]),
      predictor_2_scaled = scale_numeric(.data[[predictor_cols[[2]]]]),
      PatientCode = factor(PatientCode)
    )

  lmm_fit <- lme4::lmer(
    response_scaled ~ predictor_1_scaled + predictor_2_scaled + (1 | PatientCode),
    data = model_df
  )

  fixed_effects <- lme4::fixef(lmm_fit)
  fixed_effect_vcov <- as.matrix(stats::vcov(lmm_fit))
  patient_effects <- lme4::ranef(lmm_fit)$PatientCode %>%
    as.data.frame() %>%
    rownames_to_column("PatientCode") %>%
    transmute(PatientCode, patient_intercept = `(Intercept)`)

  patient_ranges <- plot_df %>%
    group_by(PatientCode) %>%
    summarise(
      predictor_1_min = min(.data[[predictor_cols[[1]]]]),
      predictor_1_max = max(.data[[predictor_cols[[1]]]]),
      predictor_2_min = min(.data[[predictor_cols[[2]]]]),
      predictor_2_max = max(.data[[predictor_cols[[2]]]]),
      .groups = "drop"
    ) %>%
    left_join(patient_effects, by = "PatientCode")

  all_patients <- sort(unique(plot_df$PatientCode))

  patient_line_source_df <- purrr::pmap_dfr(
    predictor_info,
    function(predictor_col, predictor_label, scaled_term, min_col, max_col, predictor_mean, predictor_sd) {
      patient_ranges %>%
        mutate(
          predictor_value = purrr::map2(
            .data[[min_col]],
            .data[[max_col]],
            ~ seq(.x, .y, length.out = 100)
          )
        ) %>%
        dplyr::select(PatientCode, patient_intercept, predictor_value) %>%
        unnest(predictor_value) %>%
        transmute(
          PatientCode,
          predictor_label,
          predictor_value,
          predictor_scaled = (predictor_value - predictor_mean) / predictor_sd,
          patient_response = response_mean + response_sd * (
            fixed_effects[["(Intercept)"]] +
              patient_intercept +
              fixed_effects[[scaled_term]] * predictor_scaled
          )
        )
    }
  )

  fixed_line_source_df <- purrr::pmap_dfr(
    predictor_info,
    function(predictor_col, predictor_label, scaled_term, min_col, max_col, predictor_mean, predictor_sd) {
      tidyr::crossing(
        PatientCode = all_patients,
        predictor_value = seq(
          min(plot_df[[predictor_col]]),
          max(plot_df[[predictor_col]]),
          length.out = 100
        )
      ) %>%
        transmute(
          PatientCode,
          predictor_label,
          predictor_value,
          predictor_scaled = (predictor_value - predictor_mean) / predictor_sd,
          fixed_response = response_mean + response_sd * (
            fixed_effects[["(Intercept)"]] +
              fixed_effects[[scaled_term]] * predictor_scaled
          ),
          fixed_se = response_sd * sqrt(
            fixed_effect_vcov["(Intercept)", "(Intercept)"] +
              predictor_scaled^2 * fixed_effect_vcov[scaled_term, scaled_term] +
              2 * predictor_scaled * fixed_effect_vcov["(Intercept)", scaled_term]
          )
        )
    }
  )

  scatter_points_df <- purrr::map2_dfr(
    predictor_cols,
    predictor_labels,
    ~ plot_df %>%
      transmute(
        PatientCode,
        predictor_label = .y,
        predictor_value = .data[[.x]],
        response
      )
  ) %>%
    mutate(predictor_label = factor(predictor_label, levels = predictor_labels))

  patient_line_df <- patient_line_source_df %>%
    transmute(
      PatientCode,
      predictor_label = factor(predictor_label, levels = predictor_labels),
      predictor_value,
      response = patient_response
    )

  fixed_line_df <- fixed_line_source_df %>%
    transmute(
      PatientCode,
      predictor_label = factor(predictor_label, levels = predictor_labels),
      predictor_value,
      response = fixed_response
    )

  fixed_ribbon_df <- fixed_line_source_df %>%
    transmute(
      PatientCode,
      predictor_label = factor(predictor_label, levels = predictor_labels),
      predictor_value,
      ymin = fixed_response - fixed_se,
      ymax = fixed_response + fixed_se
    )

  fixed_effect_df <- predictor_info %>%
    transmute(
      predictor_label = factor(predictor_label, levels = predictor_labels),
      scaled_term,
      estimate = purrr::map_dbl(scaled_term, ~ fixed_effects[[.x]]),
      se = purrr::map_dbl(scaled_term, ~ sqrt(fixed_effect_vcov[.x, .x]))
    ) %>%
    mutate(
      conf_low = estimate - 1.96 * se,
      conf_high = estimate + 1.96 * se,
      p_value = 2 * stats::pnorm(abs(estimate / se), lower.tail = FALSE),
      p_label = case_when(
        p_value < 0.001 ~ "p < 0.001",
        TRUE ~ paste0("p = ", formatC(p_value, format = "f", digits = 3))
      )
    )

  list(
    predictor_labels = predictor_labels,
    scatter_points_df = scatter_points_df,
    patient_line_df = patient_line_df,
    fixed_line_df = fixed_line_df,
    fixed_ribbon_df = fixed_ribbon_df,
    fixed_effect_df = fixed_effect_df
  )
}

make_patient_lmm_scatter <- function(score_df,
                                     predictor_cols,
                                     predictor_labels,
                                     scatter_output,
                                     width = 6,
                                     height = 3.75) {
  scatter_data <- prep_lmm_scatter_data(
    score_df = score_df,
    predictor_cols = predictor_cols,
    predictor_labels = predictor_labels
  )

  predictor_plots <- purrr::map(
    scatter_data$predictor_labels,
    function(current_predictor_label) {
      predictor_plot <- ggplot(
        dplyr::filter(scatter_data$scatter_points_df, predictor_label == current_predictor_label),
        aes(x = predictor_value, y = response)
      ) +
        geom_ribbon(
          data = dplyr::filter(scatter_data$fixed_ribbon_df, predictor_label == current_predictor_label),
          aes(x = predictor_value, ymin = ymin, ymax = ymax),
          inherit.aes = FALSE,
          fill = "black",
          alpha = 0.15
        ) +
        geom_line(
          data = dplyr::filter(scatter_data$patient_line_df, predictor_label == current_predictor_label),
          aes(x = predictor_value, y = response, color = PatientCode, group = PatientCode),
          inherit.aes = FALSE,
          linewidth = 1
        ) +
        geom_line(
          data = dplyr::filter(scatter_data$fixed_line_df, predictor_label == current_predictor_label),
          aes(x = predictor_value, y = response, group = PatientCode),
          inherit.aes = FALSE,
          color = "black",
          lty = 2,
          linewidth = 0.5
        ) +
        geom_point(aes(fill = PatientCode), size = 1.5, color = "black", shape = 21) +
        facet_grid(. ~ PatientCode, scales = "fixed") +
        scale_x_continuous(n.breaks = 4) +
        labs(
          x = NULL,
          y = "ssGSEA score",
          title = current_predictor_label
        ) +
        ggthemes::scale_color_tableau() +
        ggthemes::scale_fill_tableau() +
        theme_paper(12) +
        theme(
          legend.position = "none",
          plot.title = element_text(face = "bold", size = 10, hjust = 0)
        )

      remove_facet_strips(predictor_plot)
    }
  )

  scatter_plot <- cowplot::plot_grid(
    plotlist = predictor_plots,
    ncol = 1,
    align = "v",
    axis = "lr"
  )

  ggsave(
    filename = scatter_output,
    plot = scatter_plot,
    width = width,
    height = height,
    units = "in",
    dpi = 300
  )
}

make_shared_lmm_scatter <- function(score_df,
                                    predictor_cols,
                                    predictor_labels,
                                    scatter_output,
                                    width = 4,
                                    height = 3.75) {
  scatter_data <- prep_lmm_scatter_data(
    score_df = score_df,
    predictor_cols = predictor_cols,
    predictor_labels = predictor_labels
  )

  fixed_line_df <- scatter_data$fixed_line_df %>%
    dplyr::select(-PatientCode) %>%
    distinct()

  fixed_ribbon_df <- scatter_data$fixed_ribbon_df %>%
    dplyr::select(-PatientCode) %>%
    distinct()

  predictor_plots <- purrr::map(
    scatter_data$predictor_labels,
    function(current_predictor_label) {
      ggplot(
        dplyr::filter(scatter_data$scatter_points_df, predictor_label == current_predictor_label),
        aes(x = predictor_value, y = response)
      ) +
        geom_ribbon(
          data = dplyr::filter(fixed_ribbon_df, predictor_label == current_predictor_label),
          aes(x = predictor_value, ymin = ymin, ymax = ymax),
          inherit.aes = FALSE,
          fill = "black",
          alpha = 0.15
        ) +
        geom_line(
          data = dplyr::filter(scatter_data$patient_line_df, predictor_label == current_predictor_label),
          aes(x = predictor_value, y = response, color = PatientCode, group = PatientCode),
          inherit.aes = FALSE,
          linewidth = 0.8,
          alpha = 0.9
        ) +
        geom_line(
          data = dplyr::filter(fixed_line_df, predictor_label == current_predictor_label),
          aes(x = predictor_value, y = response),
          inherit.aes = FALSE,
          color = "black",
          lty = 2,
          linewidth = 0.7
        ) +
        geom_point(aes(fill = PatientCode), size = 1.5, color = "black", shape = 21) +
        scale_x_continuous(n.breaks = 4) +
        labs(
          x = NULL,
          y = "ssGSEA score",
          title = current_predictor_label
        ) +
        ggthemes::scale_color_tableau("Tableau 20") +
        ggthemes::scale_fill_tableau("Tableau 20") +
        theme_paper(12) +
        theme(
          legend.position = "none",
          plot.title = element_text(face = "bold", size = 10, hjust = 0)
        )
    }
  )

  scatter_plot <- cowplot::plot_grid(
    plotlist = predictor_plots,
    ncol = 1,
    align = "v",
    axis = "lr"
  )

  ggsave(
    filename = scatter_output,
    plot = scatter_plot,
    width = width,
    height = height,
    units = "in",
    dpi = 300
  )
}

make_fixed_effect_lmm_plot <- function(score_df,
                                       predictor_cols,
                                       predictor_labels,
                                       fixed_effect_output,
                                       width = 3,
                                       height = 3.75) {
  scatter_data <- prep_lmm_scatter_data(
    score_df = score_df,
    predictor_cols = predictor_cols,
    predictor_labels = predictor_labels
  )

  effect_df <- scatter_data$fixed_effect_df %>%
    mutate(
      y = 1,
      label_x = conf_high + 0.08 * pmax(abs(conf_low), abs(conf_high), abs(estimate), 0.01)
    )

  predictor_plots <- purrr::map(
    scatter_data$predictor_labels,
    function(current_predictor_label) {
      ggplot(
        dplyr::filter(effect_df, predictor_label == current_predictor_label),
        aes(y = y)
      ) +
        geom_vline(xintercept = 0, color = "grey50", lty = 2, linewidth = 0.4) +
        geom_segment(
          aes(x = conf_low, xend = conf_high, yend = y),
          linewidth = 0.7
        ) +
        geom_point(aes(x = estimate), size = 2.2) +
        geom_text(
          aes(x = label_x, label = p_label),
          hjust = 0,
          size = 3
        ) +
        scale_x_continuous(n.breaks = 4, expand = expansion(mult = c(0.15, 0.8))) +
        scale_y_continuous(limits = c(0.8, 1.2), breaks = NULL) +
        labs(
          x = NULL,
          y = NULL,
          title = current_predictor_label
        ) +
        theme_paper(12) +
        theme(
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          plot.title = element_text(face = "bold", size = 10, hjust = 0)
        )
    }
  )

  effect_plot <- cowplot::plot_grid(
    plotlist = predictor_plots,
    ncol = 1,
    align = "v",
    axis = "lr"
  )

  ggsave(
    filename = fixed_effect_output,
    plot = effect_plot,
    width = width,
    height = height,
    units = "in",
    dpi = 300
  )
}

make_patient_lmm_scatter(
  score_df = score_df,
  predictor_cols = c("Stiffness", "Viscosity"),
  predictor_labels = c("Stiffness", "Fluidity"),
  scatter_output = scatter_output,
  width = 6,
  height = 3.75
)

make_shared_lmm_scatter(
  score_df = score_df,
  predictor_cols = c("Stiffness", "Viscosity"),
  predictor_labels = c("Stiffness", "Fluidity"),
  scatter_output = shared_scatter_output,
  width = 3,
  height = 3.75
)

make_fixed_effect_lmm_plot(
  score_df = score_df,
  predictor_cols = c("Stiffness", "Viscosity"),
  predictor_labels = c("Stiffness", "Fluidity"),
  fixed_effect_output = fixed_effect_output,
  width = 1.5,
  height = 3.75
)

make_patient_lmm_scatter(
  score_df = score_df,
  predictor_cols = c("FA", "ADC"),
  predictor_labels = c("FA", "ADC"),
  scatter_output = fa_adc_scatter_output,
  width = 6,
  height = 3.75
)

make_shared_lmm_scatter(
  score_df = score_df,
  predictor_cols = c("FA", "ADC"),
  predictor_labels = c("FA", "ADC"),
  scatter_output = fa_adc_shared_scatter_output,
  width = 3,
  height = 3.75
)

make_fixed_effect_lmm_plot(
  score_df = score_df,
  predictor_cols = c("FA", "ADC"),
  predictor_labels = c("FA", "ADC"),
  fixed_effect_output = fa_adc_fixed_effect_output,
  width = 1.5,
  height = 3.75
)

# signature_genes <- c("PANX2","PANX1", "GJA10","GJD2","GJC1")

# dds <- readRDS("Figure_3/results/dds.rds")
# expr_mat <- assay(vst(dds))
# gene_symbols <- AnnotationDbi::mapIds(
#   x = org.Hs.eg.db,
#   keys = rownames(expr_mat),
#   column = "SYMBOL",
#   keytype = "ENTREZID",
#   multiVals = "first"
# )
# keep_genes <- !is.na(gene_symbols) & !duplicated(gene_symbols)
# expr_mat <- expr_mat[keep_genes, , drop = FALSE]
# rownames(expr_mat) <- unname(gene_symbols[keep_genes])

# common_samples <- intersect(score_df$SampleCode, colnames(expr_mat))
# if (length(common_samples) == 0) {
#   stop("No overlap between pathway scores and expression matrix samples.")
# }

# score_df <- score_df %>%
#   filter(SampleCode %in% common_samples) %>%
#   mutate(SampleCode = factor(SampleCode, levels = common_samples)) %>%
#   arrange(SampleCode)

# signature_genes <- signature_genes[signature_genes %in% rownames(expr_mat)]
# if (length(signature_genes) == 0) {
#   stop("No signature genes found in the expression matrix.")
# }

# expr_mat <- expr_mat[signature_genes, common_samples, drop = FALSE]
# #expr_scaled <- t(scale(t(expr_mat)))
# expr_scaled <- expr_mat
# expr_scaled[is.na(expr_scaled)] <- 0

# ssgsea_mat <- matrix(
#   score_df$response,
#   nrow = 1,
#   dimnames = list("ssGSEA score", as.character(score_df$SampleCode))
# )

# score_limit <- max(abs(score_df$response), na.rm = TRUE)
# if (!is.finite(score_limit) || score_limit == 0) {
#   score_limit <- 1
# }

# top_ha <- HeatmapAnnotation(
#   Stiffness = anno_lines(
#     score_df$Stiffness,
#     smooth = F,
#     #gp = grid::gpar(col = "#B22222", lwd = 1.2),
#     add_points = FALSE
#   ),
#   Viscosity = anno_lines(
#     score_df$Viscosity,
#     smooth = F,
#     #gp = grid::gpar(col = "#4682B4", lwd = 1.2),
#     add_points = FALSE
#   ),
#   annotation_name_gp = grid::gpar(fontsize = 9, fontface = "bold"),
#   annotation_height = grid::unit(c(10, 10), "mm"),
#   simple_anno_size = grid::unit(1.5, "mm")
# )

# ssgsea_ht <- Heatmap(
#   ssgsea_mat,
#   name = "ssGSEA",
#   col = colorRamp2(
#     c(-score_limit, 0, score_limit),
#     c("#2166AC", "white", "#B2182B")
#   ),
#   na_col = "grey90",
#   cluster_rows = FALSE,
#   cluster_columns = FALSE,
#   column_split = factor(score_df$PatientCode, levels = unique(score_df$PatientCode)),
#   cluster_column_slices = FALSE,
#   show_column_names = FALSE,
#   row_names_gp = grid::gpar(fontsize = 9),
#   top_annotation = top_ha,
#   border = TRUE,
#   height = grid::unit(7, "mm")
# )

# expr_ht <- Heatmap(
#   expr_scaled,
#   name = "Expression",
#   # col = colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B")),
#   na_col = "grey90",
#   cluster_rows = TRUE,
#   show_row_dend = FALSE,
#   cluster_columns = FALSE,
#   column_split = factor(score_df$PatientCode, levels = unique(score_df$PatientCode)),
#   cluster_column_slices = FALSE,
#   show_column_names = TRUE,
#   column_names_gp = grid::gpar(fontsize = 8),
#   row_names_gp = grid::gpar(fontsize = 9),
#   column_title = "REACTOME_ELECTRIC_TRANSMISSION_ACROSS_GAP_JUNCTIONS",
#   border = TRUE
# )

# ht <- ssgsea_ht %v% expr_ht

# pdf(heatmap_output, width = 5.5, height = 3.2)
# draw(
#   ht,
#   heatmap_legend_side = "right",
#   annotation_legend_side = "right",
#   merge_legends = FALSE,
#   padding = grid::unit(c(6, 6, 6, 6), "mm")
# )
# dev.off()
