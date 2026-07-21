#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(lme4)
  library(readr)
  library(tibble)
})

cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd_args, value = TRUE)
if (length(file_arg) > 0) {
  script_path <- normalizePath(sub("^--file=", "", file_arg[[1]]), mustWork = TRUE)
} else if (!is.null(sys.frames()[[1]]$ofile)) {
  script_path <- normalizePath(sys.frames()[[1]]$ofile, mustWork = TRUE)
} else {
  stop("Unable to determine script path.")
}

script_dir <- dirname(script_path)
repo_root <- normalizePath(file.path(script_dir, "..", ".."), mustWork = TRUE)
data_dir <- file.path(repo_root, "data", "intermediate", "figure_6")
train_data_path <- file.path(data_dir, "teacher_model_train_data.csv")
response_dir <- file.path(repo_root, "outputs", "results", "figure_6", "response")
output_path <- file.path(data_dir, "pathway_lmm_summary.csv")

if (!file.exists(train_data_path)) {
  stop("Training data file not found: ", train_data_path)
}

if (!dir.exists(response_dir)) {
  stop("Response directory not found: ", response_dir)
}

if (!requireNamespace("lmerTest", quietly = TRUE)) {
  stop("Package `lmerTest` is required to extract fixed-effect p-values.")
}

dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)

scale_numeric <- function(x) {
  x_mean <- mean(x)
  x_sd <- stats::sd(x)

  if (is.na(x_sd) || x_sd == 0) {
    return(rep(0, length(x)))
  }

  (x - x_mean) / x_sd
}

fit_one_model <- function(pathway_name, data, model_name, predictor_names) {
  model_df <- data %>%
    select(SampleCode, PatientCode, response, all_of(predictor_names)) %>%
    filter(stats::complete.cases(.))

  result_row <- tibble(
    pathway = pathway_name,
    model_name = model_name,
    n_samples = nrow(model_df),
    n_patients = dplyr::n_distinct(model_df$PatientCode),
    marginal_r2 = NA_real_,
    patient_random_intercept_variance = NA_real_,
    residual_variance = NA_real_,
    icc = NA_real_,
    intercept_estimate = NA_real_,
    intercept_p_value = NA_real_,
    stiffness_estimate = NA_real_,
    stiffness_std_error = NA_real_,
    stiffness_p_value = NA_real_,
    viscosity_estimate = NA_real_,
    viscosity_std_error = NA_real_,
    viscosity_p_value = NA_real_,
    fit_status = "ok",
    fit_message = NA_character_
  )

  if (nrow(model_df) == 0L) {
    result_row$fit_status <- "skipped_no_complete_cases"
    return(result_row)
  }

  if (dplyr::n_distinct(model_df$PatientCode) < 2L) {
    result_row$fit_status <- "skipped_one_patient"
    return(result_row)
  }

  if (nrow(model_df) < length(predictor_names) + 2L) {
    result_row$fit_status <- "skipped_too_few_samples"
    return(result_row)
  }

  response_sd <- stats::sd(model_df$response)
  if (is.na(response_sd) || response_sd == 0) {
    result_row$fit_status <- "skipped_zero_variance_response"
    return(result_row)
  }

  predictor_sds <- vapply(model_df[predictor_names], stats::sd, numeric(1))
  if (any(is.na(predictor_sds) | predictor_sds == 0)) {
    result_row$fit_status <- "skipped_zero_variance_predictor"
    result_row$fit_message <- paste(
      predictor_names[is.na(predictor_sds) | predictor_sds == 0],
      collapse = ", "
    )
    return(result_row)
  }

  model_df <- model_df %>%
    mutate(
      response = scale_numeric(.data$response),
      across(all_of(predictor_names), scale_numeric),
      PatientCode = factor(.data$PatientCode)
    )

  model_formula <- as.formula(
    paste("response ~", paste(predictor_names, collapse = " + "), "+ (1 | PatientCode)")
  )

  warning_messages <- character()
  fit <- tryCatch(
    withCallingHandlers(
      lmerTest::lmer(model_formula, data = model_df),
      warning = function(w) {
        warning_messages <<- c(warning_messages, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) e
  )

  if (inherits(fit, "error")) {
    result_row$fit_status <- "fit_error"
    result_row$fit_message <- fit$message
    return(result_row)
  }

  conv_messages <- fit@optinfo$conv$lme4$messages
  if (length(conv_messages) > 0) {
    warning_messages <- c(warning_messages, conv_messages)
  }

  coef_mat <- summary(fit)$coefficients
  p_value_col <- intersect(c("Pr(>|t|)", "Pr(>|z|)"), colnames(coef_mat))

  if ("(Intercept)" %in% rownames(coef_mat)) {
    result_row$intercept_estimate <- coef_mat["(Intercept)", "Estimate"]
    if (length(p_value_col) > 0) {
      result_row$intercept_p_value <- coef_mat["(Intercept)", p_value_col[[1]]]
    }
  }

  for (predictor_name in predictor_names) {
    estimate_col <- paste0(tolower(predictor_name), "_estimate")
    std_error_col <- paste0(tolower(predictor_name), "_std_error")
    p_value_out_col <- paste0(tolower(predictor_name), "_p_value")

    if (predictor_name %in% rownames(coef_mat)) {
      result_row[[estimate_col]] <- coef_mat[predictor_name, "Estimate"]
      result_row[[std_error_col]] <- coef_mat[predictor_name, "Std. Error"]
      if (length(p_value_col) > 0) {
        result_row[[p_value_out_col]] <- coef_mat[predictor_name, p_value_col[[1]]]
      }
    }
  }

  fixed_effect_var <- stats::var(as.numeric(stats::predict(fit, re.form = NA)))
  varcorr_df <- as.data.frame(VarCorr(fit))
  patient_var <- varcorr_df %>%
    filter(.data$grp == "PatientCode", .data$var1 == "(Intercept)") %>%
    pull(.data$vcov)

  if (length(patient_var) == 0L) {
    patient_var <- 0
  }

  residual_var <- sigma(fit)^2
  total_var <- fixed_effect_var + patient_var + residual_var
  icc_denom <- patient_var + residual_var

  if (is.na(total_var) || total_var == 0) {
    marginal_r2 <- NA_real_
  } else {
    marginal_r2 <- fixed_effect_var / total_var
  }

  if (is.na(icc_denom) || icc_denom == 0) {
    icc <- NA_real_
  } else {
    icc <- patient_var / icc_denom
  }

  result_row$marginal_r2 <- marginal_r2
  result_row$patient_random_intercept_variance <- patient_var
  result_row$residual_variance <- residual_var
  result_row$icc <- icc

  if (length(warning_messages) > 0) {
    result_row$fit_status <- "fit_warning"
    result_row$fit_message <- paste(unique(warning_messages), collapse = " | ")
  }

  result_row
}

mri_df <- read_csv(train_data_path, show_col_types = FALSE)

required_cols <- c("SampleCode", "PatientCode", "Stiffness", "Viscosity")
missing_cols <- setdiff(required_cols, names(mri_df))
if (length(missing_cols) > 0) {
  stop("Training data is missing required columns: ", paste(missing_cols, collapse = ", "))
}

mri_df <- mri_df %>%
  select(all_of(required_cols)) %>%
  distinct(SampleCode, .keep_all = TRUE)

response_files <- sort(Sys.glob(file.path(response_dir, "*.csv")))
if (length(response_files) == 0L) {
  stop("No response CSV files found in: ", response_dir)
}

model_specs <- list(
  list(model_name = "stiffness_only", predictor_names = c("Stiffness")),
  list(model_name = "viscosity_only", predictor_names = c("Viscosity")),
  list(model_name = "stiffness_viscosity", predictor_names = c("Stiffness", "Viscosity"))
)

summary_rows <- list()

message("MRI rows: ", nrow(mri_df))
message("Response files found: ", length(response_files))
message("Output file: ", output_path)

for (response_index in seq_along(response_files)) {
  response_file <- response_files[[response_index]]
  pathway_name <- sub("\\.csv$", "", basename(response_file))

  message("[", response_index, "/", length(response_files), "] pathway: ", pathway_name)

  response_df <- read_csv(
    response_file,
    col_types = cols(
      SampleCode = col_character(),
      response = col_double()
    ),
    show_col_types = FALSE
  )

  pathway_df <- mri_df %>%
    inner_join(response_df, by = "SampleCode")

  message(
    "  joined rows: ",
    nrow(pathway_df),
    " | non-missing response rows: ",
    sum(!is.na(pathway_df$response))
  )

  pathway_results <- bind_rows(lapply(model_specs, function(model_spec) {
    fit_one_model(
      pathway_name = pathway_name,
      data = pathway_df,
      model_name = model_spec$model_name,
      predictor_names = model_spec$predictor_names
    )
  }))

  if (any(pathway_results$fit_status != "ok")) {
    message(
      "  model status: ",
      paste(
        paste0(pathway_results$model_name, "=", pathway_results$fit_status),
        collapse = "; "
      )
    )
  }

  summary_rows[[response_index]] <- pathway_results
  summary_df <- bind_rows(summary_rows)
  write_csv(summary_df, output_path, na = "")
  message("  wrote rows: ", nrow(summary_df))
}

message("Completed pathway models: ", length(response_files))
message("Wrote: ", output_path)
