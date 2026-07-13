#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(tidyverse)
})

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_arg) == 0) {
  script_path <- normalizePath("figure_3/05_define_gene_signatures.R", mustWork = FALSE)
} else {
  script_path <- normalizePath(sub("^--file=", "", file_arg[1]), mustWork = FALSE)
}
project_root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)

read_deseq_result <- function(path) {
  if (!file.exists(path)) {
    stop("Missing DESeq2 result file: ", path)
  }
  read.csv(path, row.names = 1, check.names = FALSE)
}

get_ranked <- function(df, n_genes = 50, effect_col = "stat") {
  if (!all(c(effect_col, "padj") %in% colnames(df))) {
    stop("Expected columns '", effect_col, "' and 'padj' in DE table.")
  }
  ranked <- df[!is.na(df[[effect_col]]) & !is.na(df$padj), , drop = FALSE]
  if (nrow(ranked) == 0) {
    return(list(up = character(0), down = character(0)))
  }
  up <- rownames(ranked[order(ranked[[effect_col]], decreasing = TRUE), , drop = FALSE])
  down <- rownames(ranked[order(ranked[[effect_col]], decreasing = FALSE), , drop = FALSE])
  list(
    up = unique(as.character(head(up, n_genes))),
    down = unique(as.character(head(down, n_genes)))
  )
}

get_consistent_signature <- function(
  primary_df,
  secondary_df,
  primary_sign = 1,
  secondary_sign = 1,
  n_genes = 50,
  effect_col = "stat"
) {
  if (!effect_col %in% colnames(primary_df) || !effect_col %in% colnames(secondary_df)) {
    stop("Expected column '", effect_col, "' in both DE tables.")
  }

  primary_tbl <- tibble(
    gene_id = rownames(primary_df),
    primary_stat = primary_sign * primary_df[[effect_col]]
  )
  secondary_tbl <- tibble(
    gene_id = rownames(secondary_df),
    secondary_stat = secondary_sign * secondary_df[[effect_col]]
  )

  inner_join(primary_tbl, secondary_tbl, by = "gene_id") %>%
    filter(
      !is.na(primary_stat),
      !is.na(secondary_stat),
      primary_stat > 0,
      secondary_stat > 0
    ) %>%
    mutate(combined_stat = pmin(primary_stat, secondary_stat)) %>%
    arrange(desc(combined_stat), desc(primary_stat), desc(secondary_stat), gene_id) %>%
    slice_head(n = n_genes) %>%
    pull(gene_id)
}

deduplicate_triplet <- function(gene_sets) {
  if (length(gene_sets) != 3) {
    stop("deduplicate_triplet expects exactly 3 gene sets.")
  }
  shared <- Reduce(intersect, gene_sets)
  lapply(gene_sets, function(x) setdiff(x, shared))
}

convert_entrez_sets <- function(gene_sets, target_col) {
  lapply(gene_sets, function(ids) {
    ids <- unique(as.character(ids))
    map_df <- AnnotationDbi::select(
      org.Hs.eg.db,
      keys = ids,
      keytype = "ENTREZID",
      columns = target_col
    )
    vals <- unique(as.character(map_df[[target_col]]))
    vals[!is.na(vals) & vals != ""]
  })
}

define_gene_signatures <- function(
  results_dir = file.path(project_root, "outputs", "results", "figure_3"),
  output_dir = file.path(project_root, "outputs", "results", "figure_3"),
  n_genes = 50,
  save_outputs = TRUE
) {
  # 1-vs-1 contrasts
  wt_stiff_vs_softfluidic <- read_deseq_result(
    file.path(results_dir, "deseq2_wt_stiffelastic_vs_softfluidic.csv")
  )
  wt_stiff_vs_softelastic <- read_deseq_result(
    file.path(results_dir, "deseq2_wt_stiffelastic_vs_softelastic.csv")
  )
  wt_softfluidic_vs_softelastic <- read_deseq_result(
    file.path(results_dir, "deseq2_wt_softfluidic_vs_softelastic.csv")
  )
  mut_stiff_vs_softfluidic <- read_deseq_result(
    file.path(results_dir, "deseq2_mut_stiffelastic_vs_softfluidic.csv")
  )
  mut_stiff_vs_softelastic <- read_deseq_result(
    file.path(results_dir, "deseq2_mut_stiffelastic_vs_softelastic.csv")
  )
  mut_softfluidic_vs_softelastic <- read_deseq_result(
    file.path(results_dir, "deseq2_mut_softfluidic_vs_softelastic.csv")
  )

  wt_all <- list(
    StE = get_consistent_signature(
      wt_stiff_vs_softfluidic,
      wt_stiff_vs_softelastic,
      primary_sign = 1,
      secondary_sign = 1,
      n_genes = n_genes
    ),
    SoF = get_consistent_signature(
      wt_softfluidic_vs_softelastic,
      wt_stiff_vs_softfluidic,
      primary_sign = 1,
      secondary_sign = -1,
      n_genes = n_genes
    ),
    SoE = get_consistent_signature(
      wt_softfluidic_vs_softelastic,
      wt_stiff_vs_softelastic,
      primary_sign = -1,
      secondary_sign = -1,
      n_genes = n_genes
    )
  )
  wt_uniq <- deduplicate_triplet(wt_all)

  mut_all <- list(
    StE = get_consistent_signature(
      mut_stiff_vs_softfluidic,
      mut_stiff_vs_softelastic,
      primary_sign = 1,
      secondary_sign = 1,
      n_genes = n_genes
    ),
    SoF = get_consistent_signature(
      mut_softfluidic_vs_softelastic,
      mut_stiff_vs_softfluidic,
      primary_sign = 1,
      secondary_sign = -1,
      n_genes = n_genes
    ),
    SoE = get_consistent_signature(
      mut_softfluidic_vs_softelastic,
      mut_stiff_vs_softelastic,
      primary_sign = -1,
      secondary_sign = -1,
      n_genes = n_genes
    )
  )
  mut_uniq <- deduplicate_triplet(mut_all)

  # Backward-compatible aliases used by downstream scripts
  mut_St <- mut_uniq

  wt_all_ens <- convert_entrez_sets(wt_all, target_col = "ENSEMBL")
  wt_uniq_ens <- convert_entrez_sets(wt_uniq, target_col = "ENSEMBL")
  mut_all_ens <- convert_entrez_sets(mut_all, target_col = "ENSEMBL")
  mut_uniq_ens <- convert_entrez_sets(mut_uniq, target_col = "ENSEMBL")
  mut_St_ens <- mut_uniq_ens

  wt_all_symbol <- convert_entrez_sets(wt_all, target_col = "SYMBOL")
  wt_uniq_symbol <- convert_entrez_sets(wt_uniq, target_col = "SYMBOL")
  mut_all_symbol <- convert_entrez_sets(mut_all, target_col = "SYMBOL")
  mut_uniq_symbol <- convert_entrez_sets(mut_uniq, target_col = "SYMBOL")
  mut_St_symbol <- mut_uniq_symbol

  if (save_outputs) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    save(
      wt_all, wt_uniq, mut_all, mut_uniq, mut_St,
      file = file.path(output_dir, "MRE_RNA_gene_signatures_entrez.RData")
    )
    save(
      wt_all_ens, wt_uniq_ens, mut_all_ens, mut_uniq_ens, mut_St_ens,
      file = file.path(output_dir, "MRE_RNA_gene_signatures_ensembl.RData")
    )
    save(
      wt_all_symbol, wt_uniq_symbol, mut_all_symbol, mut_uniq_symbol, mut_St_symbol,
      file = file.path(output_dir, "MRE_RNA_gene_signatures_symbol.RData")
    )
  }

  list(
    wt_all = wt_all,
    wt_uniq = wt_uniq,
    mut_all = mut_all,
    mut_uniq = mut_uniq,
    mut_St = mut_St,
    wt_all_ens = wt_all_ens,
    wt_uniq_ens = wt_uniq_ens,
    mut_all_ens = mut_all_ens,
    mut_uniq_ens = mut_uniq_ens,
    mut_St_ens = mut_St_ens,
    wt_all_symbol = wt_all_symbol,
    wt_uniq_symbol = wt_uniq_symbol,
    mut_all_symbol = mut_all_symbol,
    mut_uniq_symbol = mut_uniq_symbol,
    mut_St_symbol = mut_St_symbol
  )
}

if (sys.nframe() == 0) {
  define_gene_signatures()
}
