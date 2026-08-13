#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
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

script_dir <- dirname(get_script_path())
repo_root <- normalizePath(file.path(script_dir, "..", ".."), mustWork = TRUE)
data_dir <- file.path(repo_root, "data", "intermediate", "figure_6")

trimmean_path <- file.path(data_dir, "teacher_model_trimmean_wide.csv")
patch_path <- file.path(data_dir, "teacher_model_patch_ftrs_wide.csv")
mre_path <- file.path(repo_root, "data", "raw", "clinical", "MRE_measurements_MRE_space.csv")
meta_path <- file.path(repo_root, "data", "raw", "clinical", "patient_metadata.csv")

out_joined_path <- file.path(data_dir, "teacher_model_train_data.csv")

trimmean_df <- read_csv(trimmean_path, show_col_types = FALSE)
patch_df <- read_csv(patch_path, show_col_types = FALSE)

drop_cols_exact <- c(
  "MRE_Gabs_wmnorm_mean_trimmean3d",
  "MRE_Gd_wmnorm_mean_trimmean3d",
  "MRE_Gl_wmnorm_mean_trimmean3d",
  "MRE_Y_wmnorm_mean_trimmean3d"
)

keep_cols <- !grepl("_zscore", names(trimmean_df)) & !(names(trimmean_df) %in% drop_cols_exact)
trimmean_df <- trimmean_df[, keep_cols, drop = FALSE]

if (any(grepl("_zscore", names(trimmean_df)))) {
  stop("Internal error: `_zscore` columns still present after filtering teacher features.")
}

if (any(names(trimmean_df) %in% drop_cols_exact)) {
  stop("Internal error: excluded teacher MRE wmnorm columns still present after filtering.")
}

trimmean_feature_cols <- grep("wmnorm_mean_trimmean3d$", names(trimmean_df), value = TRUE)
patch_feature_cols <- setdiff(names(patch_df), c("PatientCode", "ROIs", "SampleCode"))

teacher_df <- trimmean_df %>%
  select(any_of(c("PatientCode", "ROIs", "SampleCode")), all_of(trimmean_feature_cols)) %>%
  left_join(
    patch_df %>%
      select(any_of(c("PatientCode", "ROIs", "SampleCode")), all_of(patch_feature_cols)),
    by = c("PatientCode", "ROIs", "SampleCode")
  )

mre_df <- read_csv(mre_path, show_col_types = FALSE) %>%
  transmute(
    PatientCode = .data$Patient.code,
    ROIs = .data$ROI,
    SampleCode = paste(.data$Patient.code, .data$ROI, sep = "-"),
    Stiffness = as.numeric(.data$Stiffness),
    Viscosity = as.numeric(.data$Viscosity)
  )

meta_df <- read_csv(meta_path, show_col_types = FALSE) %>%
  transmute(
    PatientCode = .data$PatientCode,
    IDH.status = .data$`IDH status`
  )

train_df <- teacher_df %>%
  left_join(mre_df, by = c("PatientCode", "ROIs", "SampleCode")) %>%
  left_join(meta_df, by = "PatientCode") %>%
  mutate(
    stiff_elastic_score = (
      (log(.data$Stiffness + 1) - log(2)) -
        (log(.data$Viscosity + 1) - log(2))
    ) / sqrt(2)
  )

dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
write_csv(train_df, out_joined_path, na = "")

message("Teacher rows: ", nrow(teacher_df), " | Teacher cols: ", ncol(teacher_df))
message("Joined rows: ", nrow(train_df), " | Joined cols: ", ncol(train_df))
message("Wrote: ", out_joined_path)
