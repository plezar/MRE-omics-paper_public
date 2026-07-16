#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(clusterProfiler)
  library(cowplot)
})

get_script_path <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) == 0) {
    return(normalizePath("figure_4/03_enrichment_barplot.R", mustWork = FALSE))
  }
  sub("^--file=", "", file_arg[1])
}

script_path <- normalizePath(get_script_path(), mustWork = FALSE)
script_dir <- dirname(script_path)
project_root <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)

source(file.path(project_root, "src", "plotting.R"))
source(file.path(project_root, "src", "enrichment_plotting.R"))

results_root <- file.path(project_root, "outputs", "results", "figure_4", "enrichment")
output_dir <- file.path(project_root, "outputs", "figures", "figure_4", "enrichment_barplot")
height <- 1.75
width <- 2.25
n_terms <- 5
clip_width <- 26
axis_shrink <- 7
ontology <- c("BP", "CC", "MF")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

prep_enrich_unique <- function(res, n = 10, ontology = c("BP", "CC", "MF"), clip_width = 42) {
  res %>%
    as.data.frame() %>%
    dplyr::filter(ONTOLOGY %in% ontology) %>%
    dplyr::mutate(
      Description = stringr::str_trunc(Description, width = clip_width, side = "right", ellipsis = "..."),
      FDR = pmax(p.adjust, .Machine$double.xmin),
      neglogFDR = -log10(FDR)
    ) %>%
    dplyr::arrange(dplyr::desc(FoldEnrichment), p.adjust) %>%
    dplyr::distinct(Description, .keep_all = TRUE) %>%
    dplyr::arrange(p.adjust) %>%
    dplyr::slice_head(n = n)
}

comparison_dirs <- Sys.glob(file.path(results_root, "*", "*"))
comparison_dirs <- comparison_dirs[file.info(comparison_dirs)$isdir %in% TRUE]
comparison_dirs <- sort(comparison_dirs)
comparison_dirs <- comparison_dirs[!grepl("VsAll|Collapsed$", basename(comparison_dirs))]

summary_rows <- vector("list", length(comparison_dirs))
profile_map <- c(
  SoftElastic = "Soft-Elastic",
  SoftFluidic = "Soft-Fluidic",
  StiffElastic = "Stiff-Elastic",
  StiffFluidic = "Stiff-Fluidic",
  Stiff = "Stiff",
  Soft = "Soft"
)

profile_fill_low <- c(
  palette_mre_profile_low,
  Stiff = "#D99191",
  Soft = "grey80"
)

profile_fill_high <- c(
  palette_mre_profile_high,
  Stiff = "#7D1818",
  Soft = "grey50"
)

for (i in seq_along(comparison_dirs)) {
  comparison_dir <- comparison_dirs[[i]]
  contrast_group <- basename(dirname(comparison_dir))
  comparison_name <- basename(comparison_dir)
  comparison_parts <- strsplit(comparison_name, "Vs", fixed = TRUE)[[1]]

  up_profile <- unname(profile_map[[comparison_parts[[1]]]])
  down_profile <- if (length(comparison_parts) > 1) unname(profile_map[[comparison_parts[[2]]]]) else NA_character_

  up_fill_low <- if (!is.na(up_profile) && up_profile %in% names(profile_fill_low)) profile_fill_low[[up_profile]] else "#A3C1DA"
  up_fill_high <- if (!is.na(up_profile) && up_profile %in% names(profile_fill_high)) profile_fill_high[[up_profile]] else "#315B7E"
  down_fill_low <- if (!is.na(down_profile) && down_profile %in% names(profile_fill_low)) profile_fill_low[[down_profile]] else "#A3C1DA"
  down_fill_high <- if (!is.na(down_profile) && down_profile %in% names(profile_fill_high)) profile_fill_high[[down_profile]] else "#315B7E"

  up_path <- file.path(comparison_dir, "ORA", "GO_ORA_UP_ALL.rds")
  down_path <- file.path(comparison_dir, "ORA", "GO_ORA_DOWN_ALL.rds")

  up_obj <- if (file.exists(up_path)) safe_simplify(readRDS(up_path), padj_max = 0.05) else NULL
  down_obj <- if (file.exists(down_path)) safe_simplify(readRDS(down_path), padj_max = 0.05) else NULL

  up_df <- if (!is.null(up_obj)) prep_enrich_unique(as.data.frame(up_obj), n = n_terms, ontology = ontology, clip_width = clip_width) else NULL
  down_df <- if (!is.null(down_obj)) prep_enrich_unique(as.data.frame(down_obj), n = n_terms, ontology = ontology, clip_width = clip_width) else NULL

  up_plot <- NULL
  down_plot <- NULL

  if (!is.null(down_df) && nrow(down_df) > 0) {
    down_plot <- make_panel(
      down_df,
      direction = "up",
      fill_low = down_fill_low,
      fill_high = down_fill_high,
      legend_pos = "bottom",
      axis_shrink = axis_shrink,
      x_offset_fraction = 0.1,
      show_y_right = FALSE
    ) + xlab(NULL)
  }

  if (!is.null(up_df) && nrow(up_df) > 0) {
    up_plot <- make_panel(
      up_df,
      direction = "up",
      fill_low = up_fill_low,
      fill_high = up_fill_high,
      legend_pos = "bottom",
      axis_shrink = axis_shrink,
      x_offset_fraction = 0.1,
      show_y_right = FALSE
    ) + xlab(NULL)
  }

  up_output_file <- file.path(
    output_dir,
    paste0(contrast_group, "_", comparison_name, "_GO_ORA_UP_barplot.pdf")
  )
  down_output_file <- file.path(
    output_dir,
    paste0(contrast_group, "_", comparison_name, "_GO_ORA_DOWN_barplot.pdf")
  )

  if (!is.null(up_plot)) {
    ggsave(
      filename = up_output_file,
      plot = up_plot,
      width = width,
      height = height,
      units = "in",
      dpi = 300
    )
  }

  if (!is.null(down_plot)) {
    ggsave(
      filename = down_output_file,
      plot = down_plot,
      width = width,
      height = height,
      units = "in",
      dpi = 300
    )
  }

  summary_rows[[i]] <- bind_rows(
    tibble(
      group = contrast_group,
      comparison = comparison_name,
      direction = "UP",
      status = if (!is.null(up_plot)) "saved" else "skipped",
      output_file = if (!is.null(up_plot)) up_output_file else NA_character_
    ),
    tibble(
      group = contrast_group,
      comparison = comparison_name,
      direction = "DOWN",
      status = if (!is.null(down_plot)) "saved" else "skipped",
      output_file = if (!is.null(down_plot)) down_output_file else NA_character_
    )
  )
}

summary_df <- bind_rows(summary_rows)
summary_path <- file.path(output_dir, "plot_summary_pairwise.csv")
write.csv(summary_df, summary_path, row.names = FALSE)

message("Pairwise ORA barplots saved: ", sum(summary_df$status == "saved"), ".")
message("Summary written to: ", summary_path)
