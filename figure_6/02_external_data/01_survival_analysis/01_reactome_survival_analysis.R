#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(msigdbr)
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
repo_root <- normalizePath(file.path(script_dir, "..", "..", ".."), mustWork = TRUE)

project_root <- repo_root
source(file.path(repo_root, "figure_3", "07_ssgsea_survival_analysis.R"))

candidate_paths <- file.path(
  repo_root,
  "data",
  "intermediate",
  "figure_6",
  "response",
  "candidates",
  c(
    "REACTOME_CDH11_HOMOTYPIC_AND_HETEROTYPIC_INTERACTIONS.csv",
    "REACTOME_ELECTRIC_TRANSMISSION_ACROSS_GAP_JUNCTIONS.csv"
  )
)

high_color_map <- c(
  "REACTOME_CDH11_HOMOTYPIC_AND_HETEROTYPIC_INTERACTIONS" = "#FFA500",
  "REACTOME_ELECTRIC_TRANSMISSION_ACROSS_GAP_JUNCTIONS" = "#FFA500"
)

get_high_color <- function(score_name, color_map = high_color_map, default_color = "black") {
  if (score_name %in% names(color_map)) {
    return(unname(color_map[[score_name]]))
  }
  default_color
}

read_candidate_pathway_names <- function(paths = candidate_paths) {
  missing_paths <- paths[!file.exists(paths)]
  if (length(missing_paths) > 0) {
    stop("Missing candidate response file(s): ", paste(missing_paths, collapse = ", "))
  }

  for (path in paths) {
    response_df <- read.csv(path, check.names = FALSE)
    if (!all(c("SampleCode", "response") %in% colnames(response_df))) {
      stop("Expected SampleCode and response columns in: ", path)
    }
  }

  tools::file_path_sans_ext(basename(paths))
}

get_reactome_gene_sets <- function(id_type = c("symbol", "ensembl"), pathways = read_candidate_pathway_names()) {
  id_type <- match.arg(id_type)
  reactome_tbl <- as.data.frame(msigdbr(
    species = "Homo sapiens",
    category = "C2",
    subcategory = "CP:REACTOME"
  ))

  reactome_tbl <- reactome_tbl[reactome_tbl$gs_name %in% pathways, , drop = FALSE]
  if (nrow(reactome_tbl) == 0) {
    stop("No matching Reactome pathways found in msigdbr.")
  }

  if (id_type == "symbol") {
    gene_col <- "gene_symbol"
  } else {
    ensembl_cols <- c("ensembl_gene", "db_ensembl_gene", "ensembl_gene_id")
    gene_col <- ensembl_cols[ensembl_cols %in% colnames(reactome_tbl)][1]
  }

  if (length(gene_col) == 0 || is.na(gene_col) || !gene_col %in% colnames(reactome_tbl)) {
    stop("Could not find a ", id_type, " gene column in msigdbr output.")
  }

  reactome_tbl <- reactome_tbl[!is.na(reactome_tbl[[gene_col]]) & reactome_tbl[[gene_col]] != "", , drop = FALSE]
  gene_sets <- split(reactome_tbl[[gene_col]], reactome_tbl$gs_name)
  gene_sets <- lapply(gene_sets, unique)

  missing_pathways <- setdiff(pathways, names(gene_sets))
  if (length(missing_pathways) > 0) {
    stop("Missing gene sets for pathway(s): ", paste(missing_pathways, collapse = ", "))
  }

  gene_sets[pathways]
}

is_cgga_gbm <- function(dds) {
  histology <- as.character(dds$Histology)
  grade <- as.character(dds$Grade)
  !is.na(grade) & grade == "WHO IV" & !is.na(histology) & grepl("GBM", histology)
}

move_survival_figures <- function(output_dir, figure_dir, cohort_label) {
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  figure_paths <- list.files(
    output_dir,
    pattern = paste0("^", cohort_label, ".*\\.pdf$"),
    full.names = TRUE
  )
  file.copy(figure_paths, figure_dir, overwrite = TRUE)
  unlink(figure_paths)
}

run_figure6_cgga_survival <- function(
  output_dir = file.path(repo_root, "outputs", "results", "figure_6", "survival_analysis"),
  pathways = read_candidate_pathway_names(),
  color_map = high_color_map,
  plot_width = 2.81,
  plot_height = 3.45,
  figure_dir = file.path(repo_root, "outputs", "figures", "figure_6", "survival_analysis"),
  cox_width = 3.13,
  cox_height = 1.45,
  hr_xlim = c(0.6, 600),
  cox_label_spacing = TRUE
) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  gene_sets_symbol <- get_reactome_gene_sets("symbol", pathways)

  dds_325 <- readRDS(file.path(repo_root, "data", "intermediate", "figure_3", "survival", "CGGA-325.rds"))
  dds_693 <- readRDS(file.path(repo_root, "data", "intermediate", "figure_3", "survival", "CGGA-693.rds"))

  run_cgga_survival(dds_325, is_cgga_gbm(dds_325), gene_sets_symbol, "CGGA325_GBM", output_dir, color_map, plot_width, plot_height, cox_width, cox_height, hr_xlim, cox_label_spacing)
  run_cgga_survival(dds_693, is_cgga_gbm(dds_693), gene_sets_symbol, "CGGA693_GBM", output_dir, color_map, plot_width, plot_height, cox_width, cox_height, hr_xlim, cox_label_spacing)
  move_survival_figures(output_dir, figure_dir, "CGGA")

  invisible(TRUE)
}

run_figure6_tcga_survival <- function(
  output_dir = file.path(repo_root, "outputs", "results", "figure_6", "survival_analysis"),
  pathways = read_candidate_pathway_names(),
  color_map = high_color_map,
  plot_width = 2.81,
  plot_height = 3.45,
  figure_dir = file.path(repo_root, "outputs", "figures", "figure_6", "survival_analysis"),
  cox_width = 3.13,
  cox_height = 1.45,
  hr_xlim = c(0.6, 600),
  cox_label_spacing = TRUE
) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  gene_sets_ensembl <- get_reactome_gene_sets("ensembl", pathways)

  dds_gbm <- readRDS(file.path(repo_root, "data", "intermediate", "figure_3", "survival", "TCGA-GBM.rds"))
  run_tcga_survival(dds_gbm, gene_sets_ensembl, "TCGA_GBM", output_dir, color_map, plot_width, plot_height, cox_width, cox_height, hr_xlim, cox_label_spacing)
  move_survival_figures(output_dir, figure_dir, "TCGA")

  invisible(TRUE)
}

run_figure6_reactome_survival <- function(
  run_cgga = TRUE,
  run_tcga = TRUE,
  output_dir = file.path(repo_root, "outputs", "results", "figure_6", "survival_analysis"),
  figure_dir = file.path(repo_root, "outputs", "figures", "figure_6", "survival_analysis"),
  color_map = high_color_map,
  plot_width = 2.81,
  plot_height = 3.45,
  cox_width = 3.13,
  cox_height = 1.45,
  hr_xlim = c(0.6, 600),
  cox_label_spacing = TRUE
) {
  pathways <- read_candidate_pathway_names()

  if (isTRUE(run_cgga)) {
    run_figure6_cgga_survival(output_dir, pathways, color_map, plot_width, plot_height, figure_dir, cox_width, cox_height, hr_xlim, cox_label_spacing)
  }
  if (isTRUE(run_tcga)) {
    run_figure6_tcga_survival(output_dir, pathways, color_map, plot_width, plot_height, figure_dir, cox_width, cox_height, hr_xlim, cox_label_spacing)
  }

  invisible(TRUE)
}

if (sys.nframe() == 0) {
  run_figure6_reactome_survival(run_cgga = TRUE, run_tcga = TRUE)
}
