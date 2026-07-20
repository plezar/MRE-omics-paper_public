#!/usr/bin/env Rscript

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(file_arg) == 0) stop("Unable to determine script path.")
script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[[1]]), mustWork = TRUE))
repo_root <- normalizePath(file.path(script_dir, "..", "..", ".."), mustWork = TRUE)
source(file.path(repo_root, "figure_6", "02_external_data", "01_survival_analysis", "01_reactome_survival_analysis.R"))

read_mgmt_case_states <- function(path) {
  mgmt_df <- read.delim(path, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
  required <- c("Case ID", "state")
  if (!all(required %in% colnames(mgmt_df))) stop("Expected columns Case ID and state in ", path)
  if ("Tumor Descriptor" %in% colnames(mgmt_df)) {
    mgmt_df <- mgmt_df[!grepl("recurr", mgmt_df$`Tumor Descriptor`, ignore.case = TRUE), , drop = FALSE]
  }
  mgmt_df$`Case ID` <- as.character(mgmt_df$`Case ID`)
  groups <- split(as.character(mgmt_df$state), mgmt_df$`Case ID`)
  states <- vapply(groups, function(x) {
    x <- unique(na.omit(x))
    if (length(x) != 1) stop("Missing or conflicting MGMT state.")
    x[[1]]
  }, character(1))
  data.frame(Case_ID = names(states), MGMT_state = unname(states), stringsAsFactors = FALSE)
}

run_figure6_cptac_survival <- function(
  output_dir = file.path(repo_root, "outputs", "results", "figure_6", "survival_analysis"),
  pathways = read_candidate_pathway_names(),
  figure_dir = file.path(repo_root, "outputs", "figures", "figure_6", "survival_analysis"),
  plot_width = 2.81,
  plot_height = 3.45,
  cox_width = 3.13,
  cox_height = 1.45,
  hr_xlim = c(0.6, 600),
  cox_label_spacing = TRUE
) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  gene_sets_symbol <- get_reactome_gene_sets("symbol", pathways)
  dds <- readRDS(file.path(repo_root, "data", "intermediate", "figure_6", "cptac", "dds.rds"))
  mgmt <- read_mgmt_case_states(file.path(repo_root, "data", "intermediate", "figure_6", "cptac", "mgmtstp27_predictions.tsv"))

  meta <- as.data.frame(SummarizedExperiment::colData(dds))
  colnames(meta) <- gsub("\\.", "_", make.names(colnames(meta)))
  keep <- meta$Tissue_Type == "Tumor" & !is.na(meta$Case_ID) &
    !is.na(meta$VITAL_STATUS) & !grepl("recurr", meta$Tumor_Descriptor, ignore.case = TRUE)
  if (!any(keep, na.rm = TRUE)) stop("No CPTAC tumor samples with matched clinical survival data found.")
  dds <- dds[, keep]
  meta <- meta[keep, , drop = FALSE]

  state_map <- mgmt$MGMT_state
  names(state_map) <- mgmt$Case_ID
  meta$MGMT_state <- unname(state_map[meta$Case_ID])
  if (anyNA(meta$MGMT_state)) {
    meta <- meta[!is.na(meta$MGMT_state), , drop = FALSE]
    dds <- dds[, rownames(meta)]
  }

  scores <- score_ssgsea(get_filtered_vsd(dds), gene_sets_symbol)
  score_df <- aggregate(scores, by = list(Case_ID = meta$Case_ID), FUN = function(x) mean(x, na.rm = TRUE))
  meta <- meta[match(score_df$Case_ID, meta$Case_ID), , drop = FALSE]
  rownames(meta) <- score_df$Case_ID
  scores <- score_df[, colnames(scores), drop = FALSE]
  rownames(scores) <- score_df$Case_ID

  meta$Age <- suppressWarnings(as.numeric(meta$AGE))
  meta$Gender <- factor(meta$SEX)
  meta$OS_days <- ifelse(!is.na(meta$PATH_DIAG_TO_DEATH_DAYS), meta$PATH_DIAG_TO_DEATH_DAYS, meta$PATH_DIAG_TO_LAST_CONTACT_DAYS)
  meta$OS_days <- suppressWarnings(as.numeric(meta$OS_days)); meta$OS_days[meta$OS_days <= 0] <- NA_real_
  meta$OS_months <- meta$OS_days / 30.44
  meta$OS_event <- as.integer(tolower(as.character(meta$VITAL_STATUS)) == "deceased")
  recurrence <- tolower(as.character(meta$TUMOR_REOCCUR_AFTER_TREATMENT))
  meta$PFS_event <- ifelse(recurrence %in% c("true", "t", "yes", "1"), 1, ifelse(recurrence %in% c("false", "f", "no", "0"), 0, NA))
  meta$PFS_days <- ifelse(meta$PFS_event == 1, meta$PATH_DIAG_TO_TUMOR_REOCCUR_DAYS, meta$PATH_DIAG_TO_LAST_CONTACT_DAYS)
  meta$PFS_days <- suppressWarnings(as.numeric(meta$PFS_days)); meta$PFS_days[meta$PFS_days <= 0] <- NA_real_
  meta$PFS_months <- meta$PFS_days / 30.44
  analysis_df <- cbind(scores, meta)

  for (group_name in c("Methylated", "Unmethylated")) {
    group_df <- analysis_df[analysis_df$MGMT_state == ifelse(group_name == "Methylated", "M", "U"), , drop = FALSE]
    if (nrow(group_df) < 10) next
    for (score_name in colnames(scores)) {
      group_df[[paste0(score_name, "_strata")]] <- factor(ifelse(group_df[[score_name]] >= stats::quantile(group_df[[score_name]], 0.5, na.rm = TRUE), "HIGH", "LOW"), levels = c("LOW", "HIGH"))
      strata <- paste0(score_name, "_strata")
      prefix <- paste0("CPTAC_GBM_", group_name, "_", score_name)
      save_km_plot(group_df, "OS_months", "OS_event", strata, prefix, output_dir, "#FFA500", plot_width, plot_height)
      save_cox_outputs(group_df, "OS_months", "OS_event", strata, c("Age", "Gender"), prefix, output_dir, cox_width, cox_height, hr_xlim, cox_label_spacing)
      prefix <- paste0(prefix, "_PFS")
      save_km_plot(group_df, "PFS_months", "PFS_event", strata, prefix, output_dir, "#FFA500", plot_width, plot_height)
      save_cox_outputs(group_df, "PFS_months", "PFS_event", strata, c("Age", "Gender"), prefix, output_dir, cox_width, cox_height, hr_xlim, cox_label_spacing)
    }
  }

  figure_paths <- list.files(output_dir, pattern = "^CPTAC_GBM.*\\.pdf$", full.names = TRUE)
  if (length(figure_paths) > 0) file.copy(figure_paths, figure_dir, overwrite = TRUE)
  unlink(figure_paths)
  invisible(TRUE)
}

if (sys.nframe() == 0) run_figure6_cptac_survival()
