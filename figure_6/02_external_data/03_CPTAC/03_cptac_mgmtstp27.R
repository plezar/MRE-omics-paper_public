#!/usr/bin/env Rscript

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(file_arg) == 0) stop("Unable to determine script path.")
script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[[1]]), mustWork = TRUE))

data_dir <- file.path(script_dir, "..", "..", "..", "data", "raw", "external", "cptac", "methylation")
output_dir <- file.path(script_dir, "..", "..", "..", "data", "intermediate", "figure_6", "cptac")
beta_dir <- file.path(data_dir, "gdc_download_beta")
output_file <- file.path(output_dir, "mgmtstp27_predictions.tsv")

if (!dir.exists(beta_dir)) {
  cached_predictions <- file.path(data_dir, "mgmtstp27_predictions.tsv")
  if (!file.exists(cached_predictions)) stop("Missing beta directory: ", beta_dir)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  file.copy(cached_predictions, output_file, overwrite = TRUE)
  message("Using cached MGMT-STP27 predictions: ", cached_predictions)
  quit(save = "no", status = 0)
}
sample_sheet_files <- list.files(data_dir, pattern = "^gdc_sample_sheet.*\\.tsv$", full.names = TRUE)
if (length(sample_sheet_files) != 1) stop("Expected exactly one gdc sample sheet in ", data_dir)
if (!requireNamespace("mgmtstp27", quietly = TRUE)) stop("Package 'mgmtstp27' is not installed.")

sample_sheet <- read.delim(sample_sheet_files[[1]], sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
beta_files <- list.files(beta_dir, pattern = "\\.methylation_array\\.sesame\\.level3betas\\.txt$", recursive = TRUE, full.names = TRUE)
beta_files <- beta_files[!grepl("\\.partial$", beta_files)]
if (length(beta_files) == 0) {
  cached_predictions <- file.path(data_dir, "mgmtstp27_predictions.tsv")
  if (!file.exists(cached_predictions)) stop("No beta files found in ", beta_dir)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  file.copy(cached_predictions, output_file, overwrite = TRUE)
  message("Using cached MGMT-STP27 predictions: ", cached_predictions)
  quit(save = "no", status = 0)
}

sample_sheet$`File Name` <- as.character(sample_sheet$`File Name`)
if (any(duplicated(sample_sheet$`File Name`))) stop("Duplicate file names found in sample sheet.")
missing <- setdiff(basename(beta_files), sample_sheet$`File Name`)
if (length(missing) > 0) stop("Beta files missing from sample sheet: ", paste(head(missing, 10), collapse = ", "))
sample_sheet <- sample_sheet[match(basename(beta_files), sample_sheet$`File Name`), , drop = FALSE]
sample_sheet$`Case ID` <- vapply(strsplit(sample_sheet$`Case ID`, ", ", fixed = TRUE), `[[`, character(1), 1)
sample_sheet$`Sample ID` <- vapply(strsplit(sample_sheet$`Sample ID`, ", ", fixed = TRUE), `[[`, character(1), 1)

beta_to_m <- function(beta, eps = 1e-6) {
  beta <- pmin(pmax(as.numeric(beta), eps), 1 - eps)
  log2(beta / (1 - beta))
}

read_mgmt_probes <- function(file_path) {
  dat <- read.delim(file_path, sep = "\t", header = FALSE, stringsAsFactors = FALSE,
                    quote = "", comment.char = "", col.names = c("probe", "beta"), fill = TRUE)
  dat <- dat[dat$probe %in% c("cg12434587", "cg12981137"), , drop = FALSE]
  if (nrow(dat) != 2 || any(duplicated(dat$probe))) stop("Expected both MGMT probes in ", file_path)
  setNames(as.numeric(dat$beta), dat$probe)[c("cg12981137", "cg12434587")]
}

results <- list()
for (i in seq_along(beta_files)) {
  beta_values <- read_mgmt_probes(beta_files[[i]])
  if (anyNA(beta_values)) next
  m_values <- beta_to_m(beta_values)
  input_df <- data.frame(cg12981137 = m_values[[1]], cg12434587 = m_values[[2]],
                         row.names = sample_sheet$`Sample ID`[[i]])
  pred <- mgmtstp27::MGMTpredict(input_df)
  results[[length(results) + 1]] <- data.frame(
    `File ID` = sample_sheet$`File ID`[[i]], `File Name` = sample_sheet$`File Name`[[i]],
    `Case ID` = sample_sheet$`Case ID`[[i]], `Sample ID` = sample_sheet$`Sample ID`[[i]],
    `Tissue Type` = sample_sheet$`Tissue Type`[[i]],
    `Tumor Descriptor` = sample_sheet$`Tumor Descriptor`[[i]],
    `Specimen Type` = sample_sheet$`Specimen Type`[[i]],
    `Preservation Method` = sample_sheet$`Preservation Method`[[i]],
    cg12434587_beta = beta_values[["cg12434587"]], cg12981137_beta = beta_values[["cg12981137"]],
    cg12434587_m = m_values[["cg12434587"]], cg12981137_m = m_values[["cg12981137"]],
    pred = pred$pred, lower = pred$lower, upper = pred$upper, state = pred$state,
    extended = pred$extended, stringsAsFactors = FALSE, check.names = FALSE)
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.table(do.call(rbind, results), output_file, sep = "\t", row.names = FALSE, quote = FALSE)
