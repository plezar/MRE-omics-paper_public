#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

get_script_path <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) == 0) {
    return(normalizePath("figure_4/04_volcano_plot.r", mustWork = FALSE))
  }
  sub("^--file=", "", file_arg[1])
}

script_path <- normalizePath(get_script_path(), mustWork = FALSE)
script_dir <- dirname(script_path)
project_root <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)

source(file.path(project_root, "src", "plotting.R"))

results_dir <- file.path(project_root, "outputs", "results", "figure_4", "glmm_DEA")
output_dir <- file.path(project_root, "outputs", "figures", "figure_4", "volcano")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

group_token_map <- c(
  soe = "Soft-Elastic",
  sof = "Soft-Fluidic",
  ste = "Stiff-Elastic",
  stiff = "Stiff",
  soft = "Soft",
  all = "All"
)

format_group_label <- function(token) {
  token <- tolower(token)
  if (token %in% names(group_token_map)) {
    return(unname(group_token_map[[token]]))
  }
  stringr::str_to_title(gsub("_", "-", token))
}

extract_metadata <- function(file_path) {
  stem <- tools::file_path_sans_ext(basename(file_path))
  tokens <- strsplit(stem, "_", fixed = TRUE)[[1]]

  cohort <- if (length(tokens) >= 1) tokens[1] else "Unknown"
  lhs <- if (length(tokens) >= 2) tokens[2] else "Unknown"
  rhs <- if (length(tokens) >= 4 && tokens[3] == "vs") tokens[4] else "Unknown"

  up_profile <- format_group_label(lhs)
  down_profile <- format_group_label(rhs)

  list(
    stem = stem,
    cohort_label = cohort,
    up_profile = up_profile,
    down_profile = down_profile,
    title = paste0(cohort, ": ", up_profile, " vs ", down_profile)
  )
}

resolve_comparison_colors <- function(up_profile, down_profile) {
  up_col <- "#315B7E"
  up_rect_col <- "#A3C1DA"
  down_col <- "black"
  down_rect_col <- "grey90"

  if (!is.na(up_profile) && up_profile %in% names(palette_mre_profile)) {
    up_col <- palette_mre_profile[[up_profile]]
  } else if (!is.na(up_profile) && up_profile %in% names(palette_stiff_soft)) {
    up_col <- palette_stiff_soft[[up_profile]]
  }

  if (!is.na(up_profile) && up_profile %in% names(palette_mre_profile_low)) {
    up_rect_col <- palette_mre_profile_low[[up_profile]]
  }

  if (!is.na(down_profile) && down_profile %in% names(palette_mre_profile)) {
    down_col <- palette_mre_profile[[down_profile]]
  } else if (!is.na(down_profile) && down_profile %in% names(palette_stiff_soft)) {
    down_col <- palette_stiff_soft[[down_profile]]
  }

  if (!is.na(down_profile) && down_profile %in% names(palette_mre_profile_low)) {
    down_rect_col <- palette_mre_profile_low[[down_profile]]
  }

  list(
    up = up_col,
    down = down_col,
    up_rect = up_rect_col,
    down_rect = down_rect_col
  )
}

ensure_gene_symbol <- function(d) {
  if ("GeneSymbol" %in% colnames(d)) {
    d$GeneSymbol <- as.character(d$GeneSymbol)
  } else if ("symbol" %in% colnames(d)) {
    d$GeneSymbol <- as.character(d$symbol)
  } else {
    d$GeneSymbol <- NA_character_
  }

  missing_symbol <- is.na(d$GeneSymbol) | d$GeneSymbol == ""
  if (any(missing_symbol)) {
    uniprot_ids <- rownames(d)[missing_symbol]
    mapped <- suppressWarnings(AnnotationDbi::mapIds(
      org.Hs.eg.db,
      keys = uniprot_ids,
      column = "SYMBOL",
      keytype = "UNIPROT",
      multiVals = "first"
    ))
    d$GeneSymbol[missing_symbol] <- unname(mapped[uniprot_ids])
  }

  missing_symbol <- is.na(d$GeneSymbol) | d$GeneSymbol == ""
  d$GeneSymbol[missing_symbol] <- rownames(d)[missing_symbol]
  d
}

result_files <- list.files(results_dir, pattern = "\\.csv$", full.names = TRUE)
if (length(result_files) == 0) {
  stop("No GLMM result files found in: ", results_dir)
}

summary_rows <- vector("list", length(result_files))

for (i in seq_along(result_files)) {
  file_path <- result_files[i]
  meta <- extract_metadata(file_path)
  cols <- resolve_comparison_colors(meta$up_profile, meta$down_profile)

  d <- read.csv(file_path, row.names = 1, check.names = FALSE)
  required_cols <- c("coef", "pval")
  if (!all(required_cols %in% colnames(d))) {
    summary_rows[[i]] <- data.frame(
      file = basename(file_path),
      output = NA_character_,
      status = "skipped_missing_columns",
      stringsAsFactors = FALSE
    )
    next
  }

  d <- d %>%
    mutate(
      coef = as.numeric(coef),
      pval = as.numeric(pval)
    ) %>%
    filter(!is.na(coef), !is.na(pval))

  if ("padj" %in% colnames(d)) {
    d$padj <- as.numeric(d$padj)
  } else {
    d$padj <- p.adjust(d$pval, method = "BH")
  }
  d <- d %>% filter(!is.na(padj))

  if (nrow(d) == 0) {
    summary_rows[[i]] <- data.frame(
      file = basename(file_path),
      output = NA_character_,
      status = "skipped_no_rows",
      stringsAsFactors = FALSE
    )
    next
  }

  d <- ensure_gene_symbol(d)
  d$pvalue <- pmax(d$pval, .Machine$double.xmin)
  d$padj <- pmax(d$padj, .Machine$double.xmin)
  d$log2FoldChange <- d$coef

  x_abs <- max(abs(d$log2FoldChange), na.rm = TRUE)
  if (!is.finite(x_abs) || x_abs <= 0) {
    x_abs <- 2
  }
  x_abs <- max(2, ceiling(x_abs * 1.05))

  p <- volcano_plot(
    d,
    pval_colname = "pvalue",
    padj_colname = "padj",
    logfc_colname = "log2FoldChange",
    genesymbol_colname = "GeneSymbol",
    label_top_n = 10,
    fc_threshold = 0,
    ylim_min = 0,
    ylim_max = 9,
    xlim_min = -1,
    xlim_max = 1,
    hline = TRUE,
    ggrepel_force = 100,
    ggrepel_max_overlaps = 10,
    col_vec = setNames(c(cols$down, "grey85", cols$up), c(-1, 0, 1)),
    #rect_col_vec = setNames(c("white", "white"), c(-1, 1)),
    rect_col_vec = setNames(c(cols$down_rect, cols$up_rect), c(-1, 1)),
    padj_threshold = 0.05
  )

  out_name <- paste0(meta$stem, "_volcano.pdf")
  ggsave(
    plot = p,
    path = output_dir,
    filename = out_name,
    width = 6,
    height = 5,
    dpi = 700,
    units = "cm"
  )

  summary_rows[[i]] <- data.frame(
    file = basename(file_path),
    output = out_name,
    status = "saved",
    up_profile = meta$up_profile,
    down_profile = meta$down_profile,
    up_color = cols$up,
    down_color = cols$down,
    sig_up = sum(d$padj < 0.05 & d$log2FoldChange > 0, na.rm = TRUE),
    sig_down = sum(d$padj < 0.05 & d$log2FoldChange < 0, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}

summary_df <- dplyr::bind_rows(summary_rows)
summary_path <- file.path(output_dir, "volcano_plot_summary.csv")
write.csv(summary_df, summary_path, row.names = FALSE)

message("Volcano plots complete. Saved: ", sum(summary_df$status == "saved"))
message("Summary: ", summary_path)
