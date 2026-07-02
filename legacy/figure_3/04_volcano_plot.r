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
    return(normalizePath("Figure_3/04_volcano_plot.r", mustWork = FALSE))
  }
  sub("^--file=", "", file_arg[1])
}

script_path <- normalizePath(get_script_path(), mustWork = FALSE)
script_dir <- dirname(script_path)
project_root <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)

source(file.path(project_root, "utils.R"))
source(file.path(project_root, "Figure_3", "util.R"))

results_dir <- file.path(project_root, "Figure_3", "results")
output_dir <- file.path(project_root, "Figure_3", "figures", "volcano")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

profile_token_map <- c(
  softelastic = "Soft-Elastic",
  softfluidic = "Soft-Fluidic",
  stiffelastic = "Stiff-Elastic",
  stifffluidic = "Stiff-Fluidic"
)

format_group_label <- function(token) {
  token <- tolower(token)
  if (token == "all") {
    return("All")
  }
  if (token %in% names(profile_token_map)) {
    return(unname(profile_token_map[[token]]))
  }
  stringr::str_to_title(gsub("_", "-", token))
}

extract_metadata <- function(file_path) {
  stem <- tools::file_path_sans_ext(basename(file_path))
  core <- sub("^deseq2_", "", stem)
  core <- sub("_collapsed$", "", core)
  collapsed <- grepl("_collapsed$", stem)
  tokens <- strsplit(core, "_", fixed = TRUE)[[1]]

  cohort <- if (length(tokens) > 0) tokens[1] else "unknown"
  cohort_label <- dplyr::case_when(
    cohort == "wt" ~ "IDHwt",
    cohort == "mut" ~ "IDHmut",
    cohort == "int" ~ "Interaction",
    TRUE ~ toupper(cohort)
  )

  comparison <- sub("^[^_]+_", "", core)
  lhs <- sub("_vs_.*$", "", comparison)
  rhs <- sub("^.*_vs_", "", comparison)
  lhs_key <- tolower(lhs)
  rhs_key <- tolower(rhs)

  list(
    stem = stem,
    lhs = lhs,
    rhs = rhs,
    collapsed = collapsed,
    cohort_label = cohort_label,
    up_profile = if (lhs_key %in% names(profile_token_map)) unname(profile_token_map[[lhs_key]]) else NA_character_,
    down_profile = if (rhs_key %in% names(profile_token_map)) unname(profile_token_map[[rhs_key]]) else NA_character_,
    title = paste0(
      cohort_label, ": ", format_group_label(lhs),
      " vs ", format_group_label(rhs),
      if (collapsed) " (collapsed)" else ""
    )
  )
}

is_one_vs_one <- function(meta) {
  lhs_key <- tolower(meta$lhs)
  rhs_key <- tolower(meta$rhs)
  lhs_key %in% names(profile_token_map) &&
    rhs_key %in% names(profile_token_map) &&
    lhs_key != rhs_key
}

resolve_comparison_colors <- function(up_profile, down_profile) {
  up_col <- "#315B7E"
  up_rect_col <- "#A3C1DA"
  down_col <- "black"
  down_rect_col <- "grey90"

  if (!is.na(up_profile) && up_profile %in% names(palette_mre_profile)) {
    up_col <- palette_mre_profile[[up_profile]]
  }
  if (!is.na(up_profile) && up_profile %in% names(palette_mre_profile_low)) {
    up_rect_col <- palette_mre_profile_low[[up_profile]]
  }
  if (!is.na(down_profile) && down_profile %in% names(palette_mre_profile)) {
    down_col <- palette_mre_profile[[down_profile]]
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
  if ("symbol" %in% colnames(d)) {
    d$GeneSymbol <- d$symbol
  } else {
    d$GeneSymbol <- NA_character_
  }

  missing_symbol <- is.na(d$GeneSymbol) | d$GeneSymbol == ""
  if (any(missing_symbol)) {
    entrez_ids <- rownames(d)
    mapped <- AnnotationDbi::mapIds(
      org.Hs.eg.db,
      keys = entrez_ids,
      column = "SYMBOL",
      keytype = "ENTREZID",
      multiVals = "first"
    )
    d$GeneSymbol[missing_symbol] <- unname(mapped[entrez_ids[missing_symbol]])
  }

  missing_symbol <- is.na(d$GeneSymbol) | d$GeneSymbol == ""
  d$GeneSymbol[missing_symbol] <- rownames(d)[missing_symbol]
  d
}

deseq_files_all <- list.files(results_dir, pattern = "^deseq2.*\\.csv$", full.names = TRUE)
if (length(deseq_files_all) == 0) {
  stop("No DESeq2 result files found in: ", results_dir)
}

deseq_meta_all <- lapply(deseq_files_all, extract_metadata)
is_pairwise <- vapply(deseq_meta_all, is_one_vs_one, logical(1))
deseq_files <- deseq_files_all[is_pairwise]
deseq_meta <- deseq_meta_all[is_pairwise]
if (length(deseq_files) == 0) {
  stop("No one-vs-one DESeq2 files found in: ", results_dir)
}

summary_rows <- vector("list", length(deseq_files))

for (i in seq_along(deseq_files)) {
  file_path <- deseq_files[i]
  meta <- deseq_meta[[i]]
  cols <- resolve_comparison_colors(meta$up_profile, meta$down_profile)

  d <- read.csv(file_path, row.names = 1, check.names = FALSE)
  d <- d %>%
    mutate(
      pvalue = as.numeric(pvalue),
      padj = as.numeric(padj),
      log2FoldChange = as.numeric(log2FoldChange)
    ) %>%
    filter(!is.na(pvalue), !is.na(padj), !is.na(log2FoldChange))

  if (nrow(d) == 0) {
    summary_rows[[i]] <- data.frame(
      file = basename(file_path),
      output = NA_character_,
      status = "skipped_no_rows",
      up_profile = meta$up_profile,
      down_profile = meta$down_profile,
      up_color = cols$up,
      down_color = cols$down,
      stringsAsFactors = FALSE
    )
    next
  }

  d <- ensure_gene_symbol(d)
  d$pvalue <- pmax(d$pvalue, .Machine$double.xmin)
  d$padj <- pmax(d$padj, .Machine$double.xmin)

  x_abs <- max(abs(d$log2FoldChange), na.rm = TRUE)
  if (!is.finite(x_abs) || x_abs <= 0) {
    x_abs <- 2
  }
  x_abs <- max(2, ceiling(x_abs * 1.05))

  y_values <- -log10(d$padj)
  y_max <- max(y_values[is.finite(y_values)], na.rm = TRUE)
  if (!is.finite(y_max)) {
    y_max <- 5
  }
  y_max <- max(5, ceiling(y_max * 1.05))

  p <- volcano_plot(
    d,
    pval_colname = "pvalue",
    padj_colname = "padj",
    logfc_colname = "log2FoldChange",
    genesymbol_colname = "GeneSymbol",
    #title = meta$title,
    label_top_n = 10,
    fc_threshold = 0,
    ylim_min = 0,
    ylim_max = 9,
    xlim_min = -x_abs,
    xlim_max = x_abs,
    hline = TRUE,
    ggrepel_force = 100,
    ggrepel_max_overlaps = 1,
    col_vec = setNames(c(cols$down, "grey85", cols$up), c(-1, 0, 1)),
    #rect_col_vec = setNames(c(cols$down_rect, cols$up_rect), c(-1, 1)),
    rect_col_vec = setNames(c("white", "white"), c(-1, 1)),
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
