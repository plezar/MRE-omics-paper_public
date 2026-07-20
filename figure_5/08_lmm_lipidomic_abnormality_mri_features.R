#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(lme4)
  library(lmerTest)
  library(readxl)
  library(readr)
  library(tibble)
})

source("src/plotting.R")

abnormality_input <- "outputs/results/figure_5/lipidomic_abnormality_spearman.csv"
annotation_input <- "data/raw/lipidomics/Lipidomics_Annotation_minimal.csv"
mri_input <- "data/raw/mri/Measurements_ROIs_2026_reprocOnc_nCET_normalize.xlsx"
mre_input <- "data/raw/mri/MRE_measurements_MRE_space.csv"
patient_map_input <- "data/raw/private/patient_id_map.csv"

results_dir <- "outputs/results/figure_5"
figures_dir <- "outputs/figures/figure_5"
model_data_output <- file.path(results_dir, "idhwt_wm_lipidomic_abnormality_mri_lmm_data.csv")
model_results_output <- file.path(results_dir, "idhwt_wm_lipidomic_abnormality_mri_lmm_results.csv")
r2_plot_output <- file.path(figures_dir, "idhwt_wm_lipidomic_abnormality_mri_lmm_marginal_r2.pdf")
effect_plot_output <- file.path(figures_dir, "idhwt_wm_lipidomic_abnormality_mri_lmm_fixed_effects.pdf")

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

standardize <- function(x) {
  (x - mean(x)) / stats::sd(x)
}

fit_feature_lmm <- function(data, feature) {
  model_data <- data %>%
    select(Patient, lipidomic_abnormality, all_of(feature)) %>%
    filter(stats::complete.cases(.)) %>%
    rename(feature_value = all_of(feature))

  result <- tibble(
    feature = feature,
    n_samples = nrow(model_data),
    n_patients = n_distinct(model_data$Patient),
    estimate = NA_real_,
    std_error = NA_real_,
    p_value = NA_real_,
    marginal_r2 = NA_real_,
    fit_status = "ok",
    fit_message = NA_character_
  )

  if (n_distinct(model_data$Patient) < 2 || nrow(model_data) < 4 ||
      stats::sd(model_data$lipidomic_abnormality) == 0 ||
      stats::sd(model_data$feature_value) == 0) {
    result$fit_status <- "skipped_insufficient_variation"
    return(result)
  }

  model_data <- model_data %>%
    mutate(
      lipidomic_abnormality = standardize(lipidomic_abnormality),
      feature_value = standardize(feature_value),
      Patient = factor(Patient)
    )

  warning_messages <- character()
  fit <- tryCatch(
    withCallingHandlers(
      suppressMessages(
        lmer(lipidomic_abnormality ~ feature_value + (1 | Patient), data = model_data)
      ),
      warning = function(w) {
        warning_messages <<- c(warning_messages, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) e
  )

  if (inherits(fit, "error")) {
    result$fit_status <- "fit_error"
    result$fit_message <- fit$message
    return(result)
  }

  coefficients <- summary(fit)$coefficients
  result$estimate <- coefficients["feature_value", "Estimate"]
  result$std_error <- coefficients["feature_value", "Std. Error"]
  result$p_value <- coefficients["feature_value", "Pr(>|t|)"]

  fixed_effect_variance <- stats::var(as.numeric(predict(fit, re.form = NA)))
  variance_components <- as.data.frame(VarCorr(fit))
  patient_variance <- variance_components$vcov[variance_components$grp == "Patient"]
  residual_variance <- sigma(fit)^2
  result$marginal_r2 <- fixed_effect_variance /
    (fixed_effect_variance + patient_variance + residual_variance)

  convergence_messages <- fit@optinfo$conv$lme4$messages
  warning_messages <- c(warning_messages, convergence_messages)
  if (length(warning_messages) > 0) {
    result$fit_status <- "fit_warning"
    result$fit_message <- paste(unique(warning_messages), collapse = " | ")
  }

  result
}

abnormality_df <- read_csv(abnormality_input, show_col_types = FALSE) %>%
  transmute(
    Sample = gsub("_", "-", Sample),
    lipidomic_abnormality = `White matter`
  )

annotation_df <- read_csv(annotation_input, show_col_types = FALSE)
names(annotation_df)[1] <- "Sample"
annotation_df <- annotation_df %>%
  transmute(
    Sample,
    Patient = as.character(Patient),
    tumor_group = Tumortype
  )

patient_map <- read_csv(patient_map_input, show_col_types = FALSE) %>%
  transmute(PatientCode = old_patient_id, Patient = new_patient_id)

mri_features <- c("ADC", "FA", "Gd", "Gl", "Gabs", "Y", "CBV", "CBF", "MTT", "K2", "VSI", "NET")
mri_df <- read_excel(mri_input) %>%
  as.data.frame() %>%
  transmute(
    PatientCode = as.character(PatientCode),
    ROI = as.numeric(ROIs),
    across(all_of(mri_features), as.numeric)
  ) %>%
  left_join(patient_map, by = "PatientCode") %>%
  mutate(Sample = paste(Patient, ROI, sep = "-")) %>%
  select(-PatientCode, -ROI, -Patient)

mre_df <- read_csv(mre_input, show_col_types = FALSE) %>%
  transmute(
    Patient = as.character(`Patient.code`),
    Sample = paste(Patient, ROI, sep = "-"),
    Stiffness = as.numeric(Stiffness),
    Viscosity = as.numeric(Viscosity)
  ) %>%
  select(-Patient)

analysis_df <- abnormality_df %>%
  inner_join(annotation_df, by = "Sample") %>%
  filter(tumor_group == "GBM") %>%
  left_join(mri_df, by = "Sample") %>%
  left_join(mre_df, by = "Sample")

feature_names <- c(mri_features, "Stiffness", "Viscosity")
write_csv(analysis_df, model_data_output, na = "")

results_df <- bind_rows(lapply(feature_names, fit_feature_lmm, data = analysis_df)) %>%
  mutate(
    p_value_fdr = p.adjust(p_value, method = "BH"),
    feature = factor(feature, levels = feature[order(marginal_r2)])
  )

write_csv(results_df, model_results_output, na = "")

plot_df <- results_df %>%
  filter(fit_status %in% c("ok", "fit_warning")) %>%
  mutate(feature_label = recode(as.character(feature), Viscosity = "Fluidity"))

max_r2 <- max(plot_df$marginal_r2, na.rm = TRUE)
x_off <- 0.02 * max_r2

r2_plot <- ggplot(plot_df, aes(x = marginal_r2, y = feature, fill = marginal_r2)) +
  geom_col(width = 0.8, color = "black") +
  geom_text(
    aes(x = marginal_r2 + x_off, label = feature_label),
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
    expand = expansion(mult = c(0.02, 0.1)),
    limits = c(0, 1.35 * max_r2)
  ) +
  labs(x = expression("Marginal " * R^2), y = NULL) +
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

effect_plot <- ggplot(plot_df, aes(x = estimate, y = feature)) +
  geom_vline(xintercept = 0, color = "grey50", lty = 2, linewidth = 0.4) +
  geom_segment(aes(x = estimate - std_error, xend = estimate + std_error, yend = feature), linewidth = 0.7) +
  geom_point(size = 2.3, color = "black") +
  geom_text(
    aes(x = estimate + std_error + 0.08 * max(abs(estimate - std_error), abs(estimate + std_error)), label = feature_label),
    hjust = 0,
    size = 3
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.15, 0.4))) +
  labs(x = "Standardized fixed effect", y = NULL) +
  theme_paper(12) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

pdf(r2_plot_output, width = 4.5, height = 5.5)
print(r2_plot)
dev.off()

pdf(effect_plot_output, width = 3.5, height = 5)
print(effect_plot)
dev.off()

message("IDH-WT samples: ", nrow(analysis_df), "; patients: ", n_distinct(analysis_df$Patient))
message("Wrote model data: ", model_data_output)
message("Wrote model results: ", model_results_output)
message("Wrote marginal R2 plot: ", r2_plot_output)
message("Wrote fixed-effect plot: ", effect_plot_output)
