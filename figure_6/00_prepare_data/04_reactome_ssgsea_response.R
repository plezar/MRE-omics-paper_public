#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(GSVA)
  library(DESeq2)
  library(org.Hs.eg.db)
  library(msigdbr)
  library(tidyverse)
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
repo_root <- normalizePath(file.path(script_dir, "..", ".."), mustWork = TRUE)
data_dir <- file.path(repo_root, "data", "intermediate", "figure_6")

response_dir <- file.path(repo_root, "outputs", "results", "figure_6", "response")
dir.create(response_dir, recursive = TRUE, showWarnings = FALSE)

train_df <- read_csv(
  file.path(data_dir, "teacher_model_train_data.csv"),
  show_col_types = FALSE
) %>%
  filter(IDH.status == "IDHwt") %>%
  distinct(SampleCode)

dds <- readRDS(file.path(repo_root, "outputs", "results", "figure_3", "dds.rds"))

norm_mat <- assay(vst(dds))
gene_symbols <- AnnotationDbi::mapIds(
  x = org.Hs.eg.db,
  keys = rownames(norm_mat),
  column = "SYMBOL",
  keytype = "ENTREZID",
  multiVals = "first"
)
keep_genes <- !is.na(gene_symbols) & !duplicated(gene_symbols)
norm_mat <- norm_mat[keep_genes, , drop = FALSE]
rownames(norm_mat) <- unname(gene_symbols[keep_genes])

reactome_term2gene <- msigdbr(
  species = "Homo sapiens",
  category = "C2",
  subcategory = "CP:REACTOME"
) %>%
  distinct(gs_name, gs_exact_source, gene_symbol) %>%
  arrange(gs_exact_source, gs_name, gene_symbol)

reactome_gene_sets_symbol <- split(
  reactome_term2gene$gene_symbol,
  reactome_term2gene$gs_name
)
reactome_gene_sets_symbol <- lapply(reactome_gene_sets_symbol, unique)
reactome_gene_sets_symbol <- lapply(reactome_gene_sets_symbol, function(genes) {
  intersect(genes, rownames(norm_mat))
})
reactome_gene_sets_symbol <- reactome_gene_sets_symbol[lengths(reactome_gene_sets_symbol) > 0]

ssgsea_scores <- gsva(ssgseaParam(norm_mat, reactome_gene_sets_symbol))
ssgsea_scores <- t(scale(t(ssgsea_scores)))

scores_wide <- as.data.frame(t(ssgsea_scores)) %>%
  rownames_to_column("SampleCode")

response_df <- train_df %>%
  left_join(scores_wide, by = "SampleCode")

response_cols <- setdiff(names(response_df), "SampleCode")

for (term_name in response_cols) {
  write_csv(
    response_df %>% select(SampleCode, response = all_of(term_name)),
    file.path(response_dir, paste0(term_name, ".csv")),
    na = ""
  )
}

message("Reactome gene sets scored: ", length(reactome_gene_sets_symbol))
message("Samples written: ", nrow(response_df))
message("Response files written: ", length(response_cols))
message("Wrote to: ", response_dir)
