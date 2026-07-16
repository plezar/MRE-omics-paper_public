#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(clusterProfiler)
  library(cowplot)
})

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_arg) == 0) {
  script_path <- normalizePath("figure_3/03_enrichment_barplot.R", mustWork = FALSE)
} else {
  script_path <- normalizePath(sub("^--file=", "", file_arg[1]), mustWork = FALSE)
}
project_root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)

source(file.path(project_root, "src", "enrichment_plotting.R"))

results_root <- file.path(project_root, "outputs", "results", "figure_3", "enrichment")
output_dir <- file.path(project_root, "outputs", "figures", "figure_3", "enrichment_barplot")
height <- 1.75
width <- 2.25
n_terms  <- 5
clip_width <- 28
axis_shrink <- 7
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

comparison_dirs <- Sys.glob(file.path(results_root, "*", "*"))
comparison_dirs <- comparison_dirs[file.info(comparison_dirs)$isdir %in% TRUE]
comparison_dirs <- sort(comparison_dirs)
comparison_dirs <- comparison_dirs[!grepl("VsAll|Collapsed$", basename(comparison_dirs))]

summary_rows <- vector("list", length(comparison_dirs))
profile_map <- c(
  SoftElastic = "Soft-Elastic",
  SoftFluidic = "Soft-Fluidic",
  StiffElastic = "Stiff-Elastic",
  StiffFluidic = "Stiff-Fluidic"
)

for (i in seq_along(comparison_dirs)) {
  comparison_dir <- comparison_dirs[[i]]
  contrast_group <- basename(dirname(comparison_dir))
  comparison_name <- basename(comparison_dir)
  comparison_parts <- strsplit(comparison_name, "Vs", fixed = TRUE)[[1]]

  up_profile <- unname(profile_map[[comparison_parts[[1]]]])
  down_profile <- if (length(comparison_parts) > 1) unname(profile_map[[comparison_parts[[2]]]]) else NA_character_

  up_fill_low <- if (!is.na(up_profile) && up_profile %in% names(palette_mre_profile_low)) palette_mre_profile_low[[up_profile]] else "#A3C1DA"
  up_fill_high <- if (!is.na(up_profile) && up_profile %in% names(palette_mre_profile_high)) palette_mre_profile_high[[up_profile]] else "#315B7E"
  down_fill_low <- if (!is.na(down_profile) && down_profile %in% names(palette_mre_profile_low)) palette_mre_profile_low[[down_profile]] else "#A3C1DA"
  down_fill_high <- if (!is.na(down_profile) && down_profile %in% names(palette_mre_profile_high)) palette_mre_profile_high[[down_profile]] else "#315B7E"

  up_path <- file.path(comparison_dir, "ORA", "GO_ORA_UP_ALL.rds")
  down_path <- file.path(comparison_dir, "ORA", "GO_ORA_DOWN_ALL.rds")

  up_obj <- if (file.exists(up_path)) safe_simplify(readRDS(up_path), padj_max = 0.05) else NULL
  down_obj <- if (file.exists(down_path)) safe_simplify(readRDS(down_path), padj_max = 0.05) else NULL

  up_df <- if (!is.null(up_obj)) prep_enrich(as.data.frame(up_obj), n = n_terms, ontology = c("BP", "CC", "MF"), clip_width = clip_width) else NULL
  down_df <- if (!is.null(down_obj)) prep_enrich(as.data.frame(down_obj), n = n_terms, ontology = c("BP", "CC", "MF"), clip_width = clip_width) else NULL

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
    paste0(contrast_group, "_", comparison_name, "_GO_ORA_BP_UP_barplot.pdf")
  )
  down_output_file <- file.path(
    output_dir,
    paste0(contrast_group, "_", comparison_name, "_GO_ORA_BP_DOWN_barplot.pdf")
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
