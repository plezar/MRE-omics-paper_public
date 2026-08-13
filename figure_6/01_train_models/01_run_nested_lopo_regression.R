#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
})

get_script_path <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0) {
    return(normalizePath(sub("^--file=", "", file_arg[[1]]), mustWork = TRUE))
  }

  if (!is.null(sys.frames()[[1]]$ofile)) {
    return(normalizePath(sys.frames()[[1]]$ofile, mustWork = TRUE))
  }

  stop("Unable to determine script path.")
}

print_usage <- function(defaults) {
  cat(
    "Usage:\n",
    "  Rscript figure_6/01_train_models/01_run_nested_lopo_regression.R \\\n",
    "    --train-data PATH \\\n",
    "    --feature-modalities PATH \\\n",
    "    --modality-combinations PATH \\\n",
    "    --response-data PATH \\\n",
    "    [--output-dir PATH] \\\n",
    "    [--n-permutations INT] \\\n",
    "    [--jobs INT] \\\n",
    "    [--seed INT]\n\n",
    "Options:\n",
    "  --train-data PATH         Training data CSV\n",
    "  --feature-modalities PATH Feature-to-modality CSV\n",
    "  --modality-combinations PATH Text file with one modality combination per line\n",
    "  --response-data PATH      Response CSV with SampleCode,response\n",
    "  --output-dir PATH         Output directory (default: ", defaults$output_dir, ")\n",
    "  --n-permutations INT      Within-patient response permutations (default: ", defaults$n_permutations, ")\n",
    "  --jobs INT                Parallel permutation workers (default: ", defaults$jobs, ")\n",
    "  --seed INT                Base seed (default: ", defaults$seed, ")\n",
    "  --help                    Show this message\n",
    sep = ""
  )
}

parse_args <- function(args, defaults) {
  config <- defaults
  i <- 1L

  while (i <= length(args)) {
    arg <- args[[i]]

    if (arg %in% c("-h", "--help")) {
      print_usage(defaults)
      quit(save = "no", status = 0L)
    }

    if (!startsWith(arg, "--")) {
      stop("Unexpected argument: ", arg)
    }

    if (grepl("=", arg, fixed = TRUE)) {
      key <- sub("^--", "", sub("=.*$", "", arg))
      value <- sub("^[^=]*=", "", arg)
    } else {
      if (i == length(args)) {
        stop("Missing value for argument: ", arg)
      }
      key <- sub("^--", "", arg)
      i <- i + 1L
      value <- args[[i]]
    }

    if (identical(key, "train-data")) {
      config$train_data <- value
    } else if (identical(key, "feature-modalities")) {
      config$feature_modalities <- value
    } else if (identical(key, "modality-combinations")) {
      config$modality_combinations <- value
    } else if (identical(key, "response-data")) {
      config$response_data <- value
    } else if (identical(key, "output-dir")) {
      config$output_dir <- value
    } else if (identical(key, "n-permutations")) {
      config$n_permutations <- suppressWarnings(as.integer(value))
      if (is.na(config$n_permutations) || config$n_permutations < 0L) {
        stop("`--n-permutations` must be an integer >= 0.")
      }
    } else if (identical(key, "jobs")) {
      config$jobs <- suppressWarnings(as.integer(value))
      if (is.na(config$jobs) || config$jobs < 1L) {
        stop("`--jobs` must be an integer >= 1.")
      }
    } else if (identical(key, "seed")) {
      config$seed <- suppressWarnings(as.integer(value))
      if (is.na(config$seed)) {
        stop("`--seed` must be an integer.")
      }
    } else {
      stop("Unknown argument: --", key)
    }

    i <- i + 1L
  }

  required_keys <- c("train_data", "feature_modalities", "modality_combinations", "response_data")
  missing_keys <- required_keys[vapply(required_keys, function(key) {
    is.null(config[[key]]) || !nzchar(config[[key]])
  }, logical(1))]

  if (length(missing_keys) > 0) {
    print_usage(defaults)
    stop("Missing required arguments: ", paste(sprintf("--%s", gsub("_", "-", missing_keys)), collapse = ", "))
  }

  config
}

rmse_value <- function(truth, estimate) {
  sqrt(mean((truth - estimate) ^ 2))
}

pearson_value <- function(truth, estimate) {
  if (length(truth) < 2L || length(estimate) < 2L) {
    return(NA_real_)
  }

  if (!is.finite(stats::sd(truth)) || !is.finite(stats::sd(estimate)) || stats::sd(truth) == 0 || stats::sd(estimate) == 0) {
    return(NA_real_)
  }

  stats::cor(truth, estimate)
}

format_metric <- function(x) {
  if (length(x) == 0L || is.na(x)) {
    return("NA")
  }
  sprintf("%.4f", x)
}

standard_error <- function(x) {
  if (length(x) <= 1L) {
    return(NA_real_)
  }
  stats::sd(x) / sqrt(length(x))
}

bootstrap_mean_ci <- function(x, n_boot = 2000L, conf = 0.95, seed = NULL) {
  if (length(x) == 0L) {
    return(c(NA_real_, NA_real_))
  }

  if (length(x) == 1L) {
    return(c(x[[1]], x[[1]]))
  }

  if (!is.null(seed)) {
    set.seed(seed)
  }

  alpha <- (1 - conf) / 2
  boot_means <- replicate(
    n_boot,
    mean(sample(x, size = length(x), replace = TRUE))
  )

  stats::quantile(boot_means, probs = c(alpha, 1 - alpha), names = FALSE)
}

bootstrap_ratio_ci <- function(x, x_null, n_boot = 2000L, conf = 0.95, seed = NULL) {
  if (length(x) != length(x_null)) {
    stop("Bootstrap ratio inputs must have the same length.")
  }

  if (length(x) == 0L) {
    return(c(NA_real_, NA_real_))
  }

  if (length(x) == 1L) {
    ratio <- x[[1]] / x_null[[1]]
    return(c(ratio, ratio))
  }

  if (!is.null(seed)) {
    set.seed(seed)
  }

  alpha <- (1 - conf) / 2
  boot_ratios <- replicate(
    n_boot,
    {
      boot_idx <- sample.int(length(x), size = length(x), replace = TRUE)
      mean(x[boot_idx]) / mean(x_null[boot_idx])
    }
  )

  stats::quantile(boot_ratios, probs = c(alpha, 1 - alpha), names = FALSE)
}

bootstrap_difference_ci <- function(x, x_null, n_boot = 2000L, conf = 0.95, seed = NULL) {
  if (length(x) != length(x_null)) {
    stop("Bootstrap difference inputs must have the same length.")
  }

  if (length(x) == 0L) {
    return(c(NA_real_, NA_real_))
  }

  if (length(x) == 1L) {
    difference <- x[[1]] - x_null[[1]]
    return(c(difference, difference))
  }

  if (!is.null(seed)) {
    set.seed(seed)
  }

  alpha <- (1 - conf) / 2
  boot_differences <- replicate(
    n_boot,
    {
      boot_idx <- sample.int(length(x), size = length(x), replace = TRUE)
      mean(x[boot_idx]) - mean(x_null[boot_idx])
    }
  )

  stats::quantile(boot_differences, probs = c(alpha, 1 - alpha), names = FALSE)
}

finite_values <- function(x) {
  x[is.finite(x)]
}

read_modality_combinations <- function(path) {
  combination_lines <- readLines(path, warn = FALSE)
  combination_lines <- trimws(combination_lines)
  combination_lines <- combination_lines[nzchar(combination_lines)]

  if (length(combination_lines) == 0L) {
    stop("Modality combinations file is empty: ", path)
  }

  if (anyDuplicated(combination_lines)) {
    duplicated_names <- unique(combination_lines[duplicated(combination_lines)])
    stop(
      "Modality combinations file contains duplicate entries: ",
      paste(duplicated_names, collapse = ", ")
    )
  }

  tibble(combination = combination_lines)
}

build_modality_features <- function(modality_df, modality_combinations_df) {
  known_modalities <- sort(unique(modality_df$modality))

  bind_rows(lapply(modality_combinations_df$combination, function(combination_name) {
    remaining_name <- trimws(combination_name)
    modality_tokens <- character()
    ordered_modalities <- known_modalities[order(nchar(known_modalities), decreasing = TRUE)]

    while (nzchar(remaining_name)) {
      matching_modalities <- ordered_modalities[
        remaining_name %in% ordered_modalities |
          startsWith(remaining_name, paste0(ordered_modalities, "_"))
      ]

      if (length(matching_modalities) == 0L) {
        unknown_modality <- strsplit(remaining_name, "_", fixed = TRUE)[[1]][[1]]
        stop(
          "Unknown modality names in combination `",
          combination_name,
          "`: ",
          unknown_modality
        )
      }

      modality_token <- matching_modalities[[1]]
      modality_tokens <- c(modality_tokens, modality_token)
      remaining_name <- substring(remaining_name, nchar(modality_token) + 1L)
      if (nzchar(remaining_name)) {
        remaining_name <- substring(remaining_name, 2L)
      }
    }

    if (length(modality_tokens) == 0L) {
      stop("Invalid empty modality combination name: ", combination_name)
    }

    unknown_modalities <- setdiff(modality_tokens, known_modalities)
    if (length(unknown_modalities) > 0L) {
      stop(
        "Unknown modality names in combination `",
        combination_name,
        "`: ",
        paste(unknown_modalities, collapse = ", ")
      )
    }

    feature_cols <- modality_df %>%
      filter(.data$modality %in% modality_tokens) %>%
      distinct(.data$feature) %>%
      arrange(.data$feature) %>%
      pull(.data$feature)

    if (length(feature_cols) == 0L) {
      stop("No features found for modality combination: ", combination_name)
    }

    tibble(
      modality = combination_name,
      feature_cols = list(feature_cols)
    )
  }))
}

summarize_patient_rmse <- function(patient_rmse_df,
                                   overall_rmse,
                                   patient_r_df,
                                   overall_r,
                                   null_patient_rmse_df,
                                   null_patient_r_df,
                                   n_predictions,
                                   n_boot = 2000L,
                                   seed = NULL) {
  patient_rmse_values <- finite_values(patient_rmse_df$patient_rmse)
  mean_ci <- bootstrap_mean_ci(
    patient_rmse_values,
    n_boot = n_boot,
    seed = seed
  )

  paired_rmse_df <- patient_rmse_df %>%
    inner_join(null_patient_rmse_df, by = "PatientCode", suffix = c("", "_null"))

  paired_rmse_df <- paired_rmse_df %>%
    filter(is.finite(.data$patient_rmse), is.finite(.data$patient_rmse_null))

  ratio_ci <- bootstrap_ratio_ci(
    paired_rmse_df$patient_rmse,
    paired_rmse_df$patient_rmse_null,
    n_boot = n_boot,
    seed = if (is.null(seed)) NULL else seed + 100000L
  )

  patient_r_values <- finite_values(patient_r_df$patient_r)
  r_mean_ci <- bootstrap_mean_ci(
    patient_r_values,
    n_boot = n_boot,
    seed = if (is.null(seed)) NULL else seed + 200000L
  )

  tibble(
    overall_rmse = overall_rmse,
    overall_r = overall_r,
    patient_rmse_mean = mean(patient_rmse_values),
    patient_rmse_se = standard_error(patient_rmse_values),
    patient_rmse_ci_lower = mean_ci[[1]],
    patient_rmse_ci_upper = mean_ci[[2]],
    nRMSE = mean(paired_rmse_df$patient_rmse) / mean(paired_rmse_df$patient_rmse_null),
    nRMSE_ci_lower = ratio_ci[[1]],
    nRMSE_ci_upper = ratio_ci[[2]],
    patient_r_mean = mean(patient_r_values),
    patient_r_se = standard_error(patient_r_values),
    patient_r_ci_lower = r_mean_ci[[1]],
    patient_r_ci_upper = r_mean_ci[[2]],
    n_patients = nrow(patient_rmse_df),
    n_patients_with_r = length(patient_r_values),
    n_predictions = n_predictions
  )
}

normalize_logical_param <- function(x) {
  if (length(x) == 0L || is.na(x)) {
    return(NA)
  }
  isTRUE(x)
}

seed_with_offset <- function(base_seed, permutation_index = 0L, extra = 0L) {
  seed_value <- as.double(base_seed) +
    as.double(permutation_index) * 1000000 +
    as.double(extra)

  if (!is.finite(seed_value) || seed_value > .Machine$integer.max) {
    stop("Requested seed exceeds the supported integer range.")
  }

  as.integer(seed_value)
}

permute_within_patient_responses <- function(analysis_df, seed) {
  set.seed(seed)

  analysis_df %>%
    group_by(.data$PatientCode) %>%
    mutate(
      response = if (dplyr::n() <= 1L) {
        .data$response
      } else {
        sample(.data$response, size = dplyr::n(), replace = FALSE)
      }
    ) %>%
    ungroup()
}

candidate_mtry_values <- function(p) {
  if (p < 1L) {
    return(integer())
  }

  unique(sort(pmax(1L, pmin(p, as.integer(round(c(
    1,
    sqrt(p),
    p / 4,
    p / 2,
    (3 * p) / 4,
    p
  )))))))
}

param_columns <- c(
  "mtry",
  "min.node.size",
  "num.trees",
  "num.random.splits",
  "splitrule",
  "replace",
  "sample.fraction"
)

script_dir <- dirname(get_script_path())
defaults <- list(
  train_data = NULL,
  feature_modalities = NULL,
  modality_combinations = NULL,
  response_data = NULL,
  output_dir = "data/intermediate/figure_6/train_models",
  n_permutations = 1000L,
  jobs = 1L,
  seed = 20260411L
)

config <- parse_args(commandArgs(trailingOnly = TRUE), defaults)
bootstrap_iterations <- 2000L

if (!requireNamespace("ranger", quietly = TRUE)) {
  stop("Package `ranger` is required. Install it with install.packages(\"ranger\").")
}

set.seed(config$seed)

train_df <- read_csv(config$train_data, show_col_types = FALSE)
modality_df <- read_csv(config$feature_modalities, show_col_types = FALSE)
modality_combinations_df <- read_modality_combinations(config$modality_combinations)
response_df <- read_csv(config$response_data, show_col_types = FALSE)

if (!all(c("PatientCode", "SampleCode") %in% names(train_df))) {
  stop("Training data must contain `PatientCode` and `SampleCode`.")
}

if (!(ncol(response_df) == 2L && setequal(names(response_df), c("SampleCode", "response")))) {
  stop("Response data must contain exactly two columns: `SampleCode` and `response`.")
}

if (!all(c("feature", "modality") %in% names(modality_df))) {
  stop("Feature modality data must contain `feature` and `modality`.")
}

if (anyDuplicated(train_df$SampleCode)) {
  stop("Training data contains duplicated `SampleCode` values.")
}

if (anyDuplicated(response_df$SampleCode)) {
  stop("Response data contains duplicated `SampleCode` values.")
}

if (anyDuplicated(modality_df$feature)) {
  stop("Feature modality data contains duplicated `feature` values.")
}

response_df <- response_df %>%
  transmute(
    SampleCode = .data$SampleCode,
    response = as.numeric(.data$response)
  )

analysis_df <- train_df %>%
  inner_join(response_df, by = "SampleCode") %>%
  filter(!is.na(.data$response))

if (nrow(analysis_df) == 0L) {
  stop("No rows remain after joining the response data and dropping missing responses.")
}

patients <- sort(unique(analysis_df$PatientCode))
if (length(patients) < 2L) {
  stop("At least two patients with non-missing response values are required.")
}

missing_features <- setdiff(unique(modality_df$feature), names(train_df))
if (length(missing_features) > 0L) {
  stop(
    "Features listed in the modality file are missing from the training data: ",
    paste(missing_features, collapse = ", ")
  )
}

modality_features <- build_modality_features(modality_df, modality_combinations_df)

model_registry <- list(
  random_forest = list(
    grid = function(p) {
      if (p < 1L) {
        return(tibble())
      }

      mtry_values <- candidate_mtry_values(p)
      expand.grid(
        mtry = mtry_values,
        min.node.size = c(1L, 5L, 10L),
        num.trees = c(500L, 1000L),
        stringsAsFactors = FALSE
      ) %>%
        as_tibble() %>%
        mutate(
          num.random.splits = NA_integer_,
          splitrule = "variance",
          replace = NA,
          sample.fraction = NA_real_
        )
    },
    fit = function(train_data, feature_cols, params, seed) {
      fit_args <- list(
        dependent.variable.name = "response",
        data = train_data[, c(feature_cols, "response"), drop = FALSE],
        num.trees = params$num.trees,
        mtry = params$mtry,
        min.node.size = params$min.node.size,
        splitrule = params$splitrule,
        seed = seed
      )

      if (config$jobs > 1L) {
        fit_args$num.threads <- 1L
      }

      do.call(ranger::ranger, fit_args)
    },
    predict = function(fit_object, new_data, feature_cols) {
      stats::predict(fit_object, data = new_data[, feature_cols, drop = FALSE])$predictions
    }
  )
)

run_nested_lopo_analysis <- function(analysis_df,
                                     patients,
                                     modality_features,
                                     model_registry,
                                     param_columns,
                                     config,
                                     bootstrap_iterations,
                                     permutation_index = 0L,
                                     keep_detailed_outputs = TRUE,
                                     verbose = TRUE) {
  architecture_names <- names(model_registry)
  outer_prediction_rows <- list()
  outer_row_index <- 1L

  if (keep_detailed_outputs) {
    inner_result_rows <- list()
    selected_model_rows <- list()
    inner_row_index <- 1L
    selected_row_index <- 1L
  }

  for (outer_patient_index in seq_along(patients)) {
    outer_patient <- patients[[outer_patient_index]]
    outer_train_all <- analysis_df %>% filter(.data$PatientCode != outer_patient)
    outer_test_all <- analysis_df %>% filter(.data$PatientCode == outer_patient)
    inner_patients <- sort(unique(outer_train_all$PatientCode))

    if (verbose) {
      message(
        "[Outer ",
        outer_patient_index,
        "/",
        length(patients),
        "] holding out patient ",
        outer_patient,
        " | train rows: ",
        nrow(outer_train_all),
        " | test rows: ",
        nrow(outer_test_all)
      )
    }

    for (modality_index in seq_len(nrow(modality_features))) {
      modality_name <- modality_features$modality[[modality_index]]
      feature_cols <- modality_features$feature_cols[[modality_index]]

      outer_train <- outer_train_all %>%
        select(any_of(c("PatientCode", "SampleCode", "response")), all_of(feature_cols))
      outer_test <- outer_test_all %>%
        select(any_of(c("PatientCode", "SampleCode", "response")), all_of(feature_cols))

      if (anyNA(outer_train[, feature_cols, drop = FALSE]) || anyNA(outer_test[, feature_cols, drop = FALSE])) {
        stop(
          "Missing predictor values found after response filtering for modality `",
          modality_name,
          "` in outer fold patient `",
          outer_patient,
          "`."
        )
      }

      keep_feature <- vapply(feature_cols, function(feature_name) {
        values <- outer_train[[feature_name]]
        is.finite(stats::sd(values)) && stats::sd(values) > 0
      }, logical(1))
      feature_cols_used <- feature_cols[keep_feature]

      tuning_rows <- list()
      tuning_row_index <- 1L

      for (architecture_index in seq_along(architecture_names)) {
        architecture_name <- architecture_names[[architecture_index]]
        architecture <- model_registry[[architecture_name]]
        grid_df <- architecture$grid(length(feature_cols_used))

        if (nrow(grid_df) == 0L) {
          next
        }

        for (grid_index in seq_len(nrow(grid_df))) {
          params <- as.list(grid_df[grid_index, , drop = FALSE])
          inner_fold_rmses <- numeric(length(inner_patients))

          for (inner_patient_index in seq_along(inner_patients)) {
            inner_patient <- inner_patients[[inner_patient_index]]
            inner_train <- outer_train %>% filter(.data$PatientCode != inner_patient)
            inner_valid <- outer_train %>% filter(.data$PatientCode == inner_patient)

            fit_seed <- seed_with_offset(
              config$seed,
              permutation_index = permutation_index,
              extra = outer_patient_index * 10000L +
                modality_index * 1000L +
                architecture_index * 100L +
                grid_index * 10L +
                inner_patient_index
            )
            fit_object <- architecture$fit(inner_train, feature_cols_used, params, fit_seed)
            predictions <- architecture$predict(fit_object, inner_valid, feature_cols_used)
            inner_fold_rmses[[inner_patient_index]] <- rmse_value(inner_valid$response, predictions)
          }

          tuning_rows[[tuning_row_index]] <- tibble(
            modality = modality_name,
            outer_patient = outer_patient,
            architecture = architecture_name,
            mtry = if ("mtry" %in% names(params)) as.integer(params$mtry) else NA_integer_,
            min.node.size = if ("min.node.size" %in% names(params)) as.integer(params$`min.node.size`) else NA_integer_,
            num.trees = if ("num.trees" %in% names(params)) as.integer(params$`num.trees`) else NA_integer_,
            num.random.splits = if ("num.random.splits" %in% names(params)) as.integer(params$`num.random.splits`) else NA_integer_,
            splitrule = if ("splitrule" %in% names(params)) as.character(params$splitrule) else NA_character_,
            replace = if ("replace" %in% names(params)) normalize_logical_param(params$replace) else NA,
            sample.fraction = if ("sample.fraction" %in% names(params)) as.numeric(params$`sample.fraction`) else NA_real_,
            mean_inner_rmse = mean(inner_fold_rmses),
            n_inner_patients = length(inner_patients),
            n_features_used = length(feature_cols_used),
            architecture_order = architecture_index,
            grid_order = grid_index
          )
          tuning_row_index <- tuning_row_index + 1L
        }
      }

      tuning_df <- bind_rows(tuning_rows) %>%
        arrange(.data$mean_inner_rmse, .data$architecture_order, .data$grid_order) %>%
        mutate(rank = row_number())

      if (nrow(tuning_df) == 0L) {
        stop("No valid tuning configurations were produced for modality `", modality_name, "`.")
      }

      best_row <- tuning_df %>% slice(1)
      selected_architecture_name <- best_row$architecture[[1]]
      selected_architecture <- model_registry[[selected_architecture_name]]
      selected_params <- as.list(best_row[1, param_columns, drop = FALSE])
      outer_fit_seed <- seed_with_offset(
        config$seed,
        permutation_index = permutation_index,
        extra = outer_patient_index * 10000L +
          modality_index * 1000L +
          best_row$architecture_order[[1]] * 100L +
          best_row$grid_order[[1]]
      )
      selected_fit <- selected_architecture$fit(outer_train, feature_cols_used, selected_params, outer_fit_seed)
      outer_predictions <- selected_architecture$predict(selected_fit, outer_test, feature_cols_used)
      outer_fold_rmse <- rmse_value(outer_test$response, outer_predictions)

      if (verbose) {
        message(
          "  - ",
          modality_name,
          " | best: ",
          selected_architecture_name,
          " | inner RMSE: ",
          format_metric(best_row$mean_inner_rmse[[1]]),
          " | outer RMSE: ",
          format_metric(outer_fold_rmse),
          " | features: ",
          length(feature_cols_used)
        )
      }

      if (keep_detailed_outputs) {
        inner_result_rows[[inner_row_index]] <- tuning_df %>%
          select(
            modality,
            outer_patient,
            architecture,
            all_of(param_columns),
            mean_inner_rmse,
            n_inner_patients,
            n_features_used,
            rank
          )
        inner_row_index <- inner_row_index + 1L

        selected_model_rows[[selected_row_index]] <- best_row %>%
          transmute(
            modality = .data$modality,
            outer_patient = .data$outer_patient,
            architecture = .data$architecture,
            mtry = .data$mtry,
            `min.node.size` = .data$`min.node.size`,
            `num.trees` = .data$`num.trees`,
            `num.random.splits` = .data$`num.random.splits`,
            splitrule = .data$splitrule,
            replace = .data$replace,
            `sample.fraction` = .data$`sample.fraction`,
            best_mean_inner_rmse = .data$mean_inner_rmse,
            n_train_rows = nrow(outer_train),
            n_test_rows = nrow(outer_test),
            n_features_used = .data$n_features_used
          )
        selected_row_index <- selected_row_index + 1L
      }

      outer_prediction_rows[[outer_row_index]] <- tibble(
        modality = modality_name,
        outer_patient = outer_patient,
        SampleCode = outer_test$SampleCode,
        PatientCode = outer_test$PatientCode,
        observed = outer_test$response,
        predicted = as.numeric(outer_predictions),
        selected_architecture = selected_architecture_name,
        mtry = best_row$mtry[[1]],
        min.node.size = best_row$`min.node.size`[[1]],
        num.trees = best_row$`num.trees`[[1]],
        num.random.splits = best_row$`num.random.splits`[[1]],
        splitrule = best_row$splitrule[[1]],
        replace = best_row$replace[[1]],
        sample.fraction = best_row$`sample.fraction`[[1]]
      )
      outer_row_index <- outer_row_index + 1L
    }
  }

  outer_predictions_df <- bind_rows(outer_prediction_rows) %>%
    arrange(modality, outer_patient, SampleCode)

  null_prediction_rows <- list()

  for (outer_patient in patients) {
    null_train <- analysis_df %>% filter(.data$PatientCode != outer_patient)
    null_test <- analysis_df %>% filter(.data$PatientCode == outer_patient)
    null_mean_prediction <- mean(null_train$response)

    null_prediction_rows[[length(null_prediction_rows) + 1L]] <- tibble(
      PatientCode = null_test$PatientCode,
      SampleCode = null_test$SampleCode,
      observed = null_test$response,
      predicted = rep(null_mean_prediction, nrow(null_test))
    )
  }

  null_predictions_df <- bind_rows(null_prediction_rows) %>%
    arrange(PatientCode, SampleCode)

  null_patient_rmse_df <- null_predictions_df %>%
    group_by(.data$PatientCode) %>%
    summarise(patient_rmse = rmse_value(.data$observed, .data$predicted), .groups = "drop")

  null_patient_r_df <- null_predictions_df %>%
    group_by(.data$PatientCode) %>%
    summarise(patient_r = pearson_value(.data$observed, .data$predicted), .groups = "drop")

  null_summary_row <- summarize_patient_rmse(
    patient_rmse_df = null_patient_rmse_df,
    overall_rmse = rmse_value(null_predictions_df$observed, null_predictions_df$predicted),
    patient_r_df = null_patient_r_df,
    overall_r = pearson_value(null_predictions_df$observed, null_predictions_df$predicted),
    null_patient_rmse_df = null_patient_rmse_df,
    null_patient_r_df = null_patient_r_df,
    n_predictions = nrow(null_predictions_df),
    n_boot = bootstrap_iterations,
    seed = seed_with_offset(config$seed, permutation_index = permutation_index)
  ) %>%
    mutate(
      modality = "null_reference",
      .before = 1
    )

  summary_metrics_df <- outer_predictions_df %>%
    group_by(.data$modality) %>%
    group_modify(function(.x, .y) {
      patient_rmse_df <- .x %>%
        group_by(.data$PatientCode) %>%
        summarise(patient_rmse = rmse_value(.data$observed, .data$predicted), .groups = "drop")

      patient_r_df <- .x %>%
        group_by(.data$PatientCode) %>%
        summarise(patient_r = pearson_value(.data$observed, .data$predicted), .groups = "drop")

      summarize_patient_rmse(
        patient_rmse_df = patient_rmse_df,
        overall_rmse = rmse_value(.x$observed, .x$predicted),
        patient_r_df = patient_r_df,
        overall_r = pearson_value(.x$observed, .x$predicted),
        null_patient_rmse_df = null_patient_rmse_df,
        null_patient_r_df = null_patient_r_df,
        n_predictions = nrow(.x),
        n_boot = bootstrap_iterations,
        seed = seed_with_offset(
          config$seed,
          permutation_index = permutation_index,
          extra = match(.y$modality[[1]], modality_features$modality)
        )
      )
    }) %>%
    ungroup() %>%
    bind_rows(null_summary_row) %>%
    arrange(modality)

  if (verbose) {
    message(
      "Null reference | overall RMSE: ",
      format_metric(null_summary_row$overall_rmse[[1]]),
      " | patient RMSE mean: ",
      format_metric(null_summary_row$patient_rmse_mean[[1]])
    )
  }

  inner_results_df <- NULL
  selected_models_df <- NULL

  if (keep_detailed_outputs) {
    inner_results_df <- bind_rows(inner_result_rows) %>%
      arrange(modality, outer_patient, rank, architecture)
    selected_models_df <- bind_rows(selected_model_rows) %>%
      arrange(modality, outer_patient)
  }

  list(
    outer_predictions_df = outer_predictions_df,
    inner_results_df = inner_results_df,
    selected_models_df = selected_models_df,
    summary_metrics_df = summary_metrics_df
  )
}

summarize_permutation_results <- function(observed_summary_metrics_df,
                                          permutation_scores_df,
                                          n_permutations) {
  if (nrow(permutation_scores_df) == 0L) {
    permutation_summary_df <- observed_summary_metrics_df %>%
      filter(.data$modality != "null_reference") %>%
      transmute(
        modality = .data$modality,
        n_permutations = n_permutations,
        nRMSE_perm_mean = NA_real_,
        nRMSE_perm_sd = NA_real_,
        nRMSE_perm_q025 = NA_real_,
        nRMSE_perm_q975 = NA_real_,
        nRMSE_perm_p_value = NA_real_
      )
  } else {
    permutation_p_values_df <- observed_summary_metrics_df %>%
      filter(.data$modality != "null_reference") %>%
      rowwise() %>%
      transmute(
        modality = .data$modality,
        nRMSE_perm_p_value = (1 + sum(
          permutation_scores_df$nRMSE[permutation_scores_df$modality == .data$modality] <= .data$nRMSE
        )) / (n_permutations + 1)
      ) %>%
      ungroup()

    permutation_summary_df <- permutation_scores_df %>%
      group_by(.data$modality) %>%
      summarise(
        n_permutations = n(),
        nRMSE_perm_mean = mean(.data$nRMSE),
        nRMSE_perm_sd = if (n() > 1L) stats::sd(.data$nRMSE) else NA_real_,
        nRMSE_perm_q025 = stats::quantile(.data$nRMSE, probs = 0.025, names = FALSE),
        nRMSE_perm_q975 = stats::quantile(.data$nRMSE, probs = 0.975, names = FALSE),
        .groups = "drop"
      ) %>%
      left_join(
        observed_summary_metrics_df %>%
          filter(.data$modality != "null_reference") %>%
          select(modality),
        by = "modality"
      ) %>%
      left_join(permutation_p_values_df, by = "modality") %>%
      select(
        modality,
        n_permutations,
        nRMSE_perm_mean,
        nRMSE_perm_sd,
        nRMSE_perm_q025,
        nRMSE_perm_q975,
        nRMSE_perm_p_value
      )
  }

  observed_summary_metrics_df %>%
    left_join(permutation_summary_df, by = "modality") %>%
    mutate(
      n_permutations = if_else(.data$modality == "null_reference", NA_integer_, as.integer(.data$n_permutations)),
      nRMSE_perm_mean = if_else(.data$modality == "null_reference", NA_real_, .data$nRMSE_perm_mean),
      nRMSE_perm_sd = if_else(.data$modality == "null_reference", NA_real_, .data$nRMSE_perm_sd),
      nRMSE_perm_q025 = if_else(.data$modality == "null_reference", NA_real_, .data$nRMSE_perm_q025),
      nRMSE_perm_q975 = if_else(.data$modality == "null_reference", NA_real_, .data$nRMSE_perm_q975),
      nRMSE_perm_p_value = if_else(.data$modality == "null_reference", NA_real_, .data$nRMSE_perm_p_value)
    )
}

run_permutation_task <- function(permutation_index,
                                 analysis_df,
                                 patients,
                                 modality_features,
                                 model_registry,
                                 param_columns,
                                 config,
                                 bootstrap_iterations) {
  permuted_analysis_df <- permute_within_patient_responses(
    analysis_df,
    seed = seed_with_offset(
      config$seed,
      permutation_index = permutation_index,
      extra = 500000L
    )
  )

  permutation_run <- run_nested_lopo_analysis(
    analysis_df = permuted_analysis_df,
    patients = patients,
    modality_features = modality_features,
    model_registry = model_registry,
    param_columns = param_columns,
    config = config,
    bootstrap_iterations = bootstrap_iterations,
    permutation_index = permutation_index,
    keep_detailed_outputs = FALSE,
    verbose = FALSE
  )

  permutation_run$summary_metrics_df %>%
    filter(.data$modality != "null_reference") %>%
    transmute(
      permutation = permutation_index,
      modality = .data$modality,
      nRMSE = .data$nRMSE
    )
}

message(
  "Starting nested LOPO regression | patients: ",
  length(patients),
  " | modalities: ",
  nrow(modality_features),
  " | permutations: ",
  config$n_permutations,
  " | jobs: ",
  min(config$jobs, max(1L, config$n_permutations))
)

observed_run <- run_nested_lopo_analysis(
  analysis_df = analysis_df,
  patients = patients,
  modality_features = modality_features,
  model_registry = model_registry,
  param_columns = param_columns,
  config = config,
  bootstrap_iterations = bootstrap_iterations,
  permutation_index = 0L,
  keep_detailed_outputs = TRUE,
  verbose = TRUE
)

permutation_score_rows <- vector("list", config$n_permutations)

if (config$n_permutations > 0L) {
  worker_count <- min(config$jobs, config$n_permutations)

  if (worker_count == 1L) {
    progress_step <- max(1L, config$n_permutations %/% 20L)

    for (permutation_index in seq_len(config$n_permutations)) {
      if (permutation_index == 1L ||
          permutation_index == config$n_permutations ||
          permutation_index %% progress_step == 0L) {
        message(
          "Permutation ",
          permutation_index,
          "/",
          config$n_permutations
        )
      }

      permutation_score_rows[[permutation_index]] <- run_permutation_task(
        permutation_index = permutation_index,
        analysis_df = analysis_df,
        patients = patients,
        modality_features = modality_features,
        model_registry = model_registry,
        param_columns = param_columns,
        config = config,
        bootstrap_iterations = bootstrap_iterations
      )
    }
  } else {
    message("Running permutations in parallel with ", worker_count, " workers")

    permutation_score_rows <- parallel::mclapply(
      X = seq_len(config$n_permutations),
      FUN = run_permutation_task,
      analysis_df = analysis_df,
      patients = patients,
      modality_features = modality_features,
      model_registry = model_registry,
      param_columns = param_columns,
      config = config,
      bootstrap_iterations = bootstrap_iterations,
      mc.cores = worker_count,
      mc.preschedule = FALSE
    )
  }
}

if (config$n_permutations == 0L) {
  permutation_nrmse_scores_df <- tibble(
    permutation = integer(),
    modality = character(),
    nRMSE = double()
  )
} else {
  permutation_nrmse_scores_df <- bind_rows(permutation_score_rows) %>%
    arrange(.data$permutation, .data$modality)
}

summary_metrics_df <- summarize_permutation_results(
  observed_summary_metrics_df = observed_run$summary_metrics_df,
  permutation_scores_df = permutation_nrmse_scores_df,
  n_permutations = config$n_permutations
)

dir.create(config$output_dir, recursive = TRUE, showWarnings = FALSE)

write_csv(observed_run$outer_predictions_df, file.path(config$output_dir, "outer_fold_predictions.csv"), na = "")
write_csv(observed_run$inner_results_df, file.path(config$output_dir, "inner_cv_tuning_results.csv"), na = "")
write_csv(observed_run$selected_models_df, file.path(config$output_dir, "selected_models.csv"), na = "")
write_csv(permutation_nrmse_scores_df, file.path(config$output_dir, "permutation_nrmse_scores.csv"), na = "")
write_csv(summary_metrics_df, file.path(config$output_dir, "summary_metrics.csv"), na = "")

message("Patients used: ", length(patients))
message("Modalities modeled: ", nrow(modality_features))
message("Wrote: ", file.path(config$output_dir, "outer_fold_predictions.csv"))
message("Wrote: ", file.path(config$output_dir, "inner_cv_tuning_results.csv"))
message("Wrote: ", file.path(config$output_dir, "selected_models.csv"))
message("Wrote: ", file.path(config$output_dir, "permutation_nrmse_scores.csv"))
message("Wrote: ", file.path(config$output_dir, "summary_metrics.csv"))
