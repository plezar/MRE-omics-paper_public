suppressPackageStartupMessages({
  library(BayesPrism)
  library(DESeq2)
  library(tidyverse)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

extract_malignant_counts <- function(bp_obj, expected_samples) {
  expr <- BayesPrism::get.exp(
    bp = bp_obj,
    state.or.type = "type",
    cell.name = "Malignant"
  )
  expr <- as.matrix(expr)

  row_hits <- sum(rownames(expr) %in% expected_samples)
  col_hits <- sum(colnames(expr) %in% expected_samples)

  if (row_hits == 0 && col_hits == 0) {
    stop("Could not match BayesPrism malignant expression matrix to sample IDs.")
  }

  if (row_hits >= col_hits) {
    expr <- expr[expected_samples[expected_samples %in% rownames(expr)], , drop = FALSE]
    counts <- t(expr)
  } else {
    expr <- expr[, expected_samples[expected_samples %in% colnames(expr)], drop = FALSE]
    counts <- expr
  }

  counts <- counts[, expected_samples[expected_samples %in% colnames(counts)], drop = FALSE]
  counts[is.na(counts)] <- 0
  counts <- round(pmax(counts, 0))
  storage.mode(counts) <- "integer"
  counts
}

collapse_to_entrez <- function(counts_mat) {
  gene_ids <- rownames(counts_mat)
  is_entrez <- grepl("^[0-9]+$", gene_ids)

  if (mean(is_entrez) >= 0.8) {
    symbol <- AnnotationDbi::mapIds(
      org.Hs.eg.db,
      keys = gene_ids,
      column = "SYMBOL",
      keytype = "ENTREZID",
      multiVals = "first"
    )
    return(list(
      counts = counts_mat,
      gene_symbols = unname(symbol[rownames(counts_mat)])
    ))
  }

  entrez <- AnnotationDbi::mapIds(
    org.Hs.eg.db,
    keys = gene_ids,
    column = "ENTREZID",
    keytype = "SYMBOL",
    multiVals = "first"
  )

  keep <- !is.na(entrez) & entrez != ""
  if (!any(keep)) {
    stop("No gene symbols from BayesPrism malignant matrix mapped to ENTREZ IDs.")
  }

  counts_entrez <- rowsum(
    counts_mat[keep, , drop = FALSE],
    group = entrez[keep],
    reorder = FALSE
  )
  counts_entrez <- round(pmax(counts_entrez, 0))
  storage.mode(counts_entrez) <- "integer"

  symbol_map <- tibble(
    entrez = unname(entrez[keep]),
    symbol = gene_ids[keep]
  ) %>%
    distinct(entrez, .keep_all = TRUE)

  gene_symbols <- setNames(symbol_map$symbol, symbol_map$entrez)

  list(
    counts = counts_entrez,
    gene_symbols = unname(gene_symbols[rownames(counts_entrez)])
  )
}

run_deseq <- function(count_mat, meta_df, keep_genes, design_formula) {
  meta_df <- meta_df[colnames(count_mat), , drop = FALSE]
  dds <- DESeqDataSetFromMatrix(
    countData = count_mat,
    colData = meta_df,
    design = design_formula
  )
  dds <- dds[keep_genes, ]
  dds <- estimateSizeFactors(dds, type = "poscounts")
  DESeq(dds)
}

tidy_res <- function(res_obj, gene_symbols, drop_na_padj = TRUE) {
  out <- as.data.frame(res_obj)
  out$symbol <- gene_symbols[rownames(out)]
  out <- out %>% arrange(padj)
  if (drop_na_padj) {
    out <- out %>% drop_na(padj)
  }
  out
}

write_res <- function(df, out_dir, filename) {
  write.csv(df, file.path(out_dir, filename), row.names = TRUE)
}

# Paths --------------------------------------------------------------
out_dir <- "outputs/results/figure_3/gbm_care/IDH-WT/bayesprism_malignant_gbmcare"
cache_dir <- "data/intermediate/figure_3/gbm_care/IDH-WT"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

# Metadata -----------------------------------------------------------
mre_clusters <- read.csv("outputs/results/figure_2/MRE_clusters.csv", row.names = 1)
anno_rna_dta <- read.csv("data/raw/transcriptomics/Anno_RNA_CLEAN_minimal.csv", row.names = 1)
anno_rna_dta$Sample <- rownames(anno_rna_dta)

anno_rna_dta <- anno_rna_dta %>%
  left_join(mre_clusters, by = "Sample") %>%
  filter(!is.na(cluster_name)) %>%
  mutate(clusterName = factor(cluster_name, levels = c("Soft-Elastic", "Soft-Fluidic", "Stiff-Elastic")))

rownames(anno_rna_dta) <- anno_rna_dta$Sample

for (lvl in levels(anno_rna_dta$clusterName)) {
  col_nm <- gsub("-", "_", lvl)
  anno_rna_dta[[col_nm]] <- factor(
    ifelse(anno_rna_dta$clusterName == lvl, "1", "0"),
    levels = c("0", "1")
  )
}

# Load BayesPrism malignant expression -------------------------------
bp_wt <- readRDS("data/intermediate/figure_3/gbm_care/IDH-WT/BayesPrism_res_GBM-CARE_reannotated.rds")

meta_wt <- anno_rna_dta[anno_rna_dta$Tumortype == "GBM", , drop = FALSE]

counts_wt <- extract_malignant_counts(bp_wt, expected_samples = rownames(meta_wt))

meta_wt <- anno_rna_dta[colnames(counts_wt), , drop = FALSE]
stopifnot(identical(rownames(meta_wt), colnames(counts_wt)))

# Ensure ENTREZ IDs for downstream compatibility ---------------------
collapsed <- collapse_to_entrez(counts_wt)
counts_wt <- collapsed$counts
gene_symbols <- setNames(collapsed$gene_symbols, rownames(counts_wt))

# gene-level filtering similar to Figure_3/01_deseq2.R
keep <- rowSums(counts_wt >= 10) >= min(table(meta_wt$clusterName))

# WT: 1 vs 1 ---------------------------------------------------------
dds_wt <- run_deseq(
  count_mat = counts_wt,
  meta_df = meta_wt,
  keep_genes = keep,
  design_formula = ~ 1
)
saveRDS(dds_wt, file.path(cache_dir, "dds_malignant_gbmcare_wt.rds"))

# res_wt_stiffelastic_vs_softfluidic <- results(
#   dds_wt,
#   contrast = c("clusterName", "Stiff.Elastic", "Soft.Fluidic")
# )
# res_wt_stiffelastic_vs_softelastic <- results(
#   dds_wt,
#   name = "clusterNameStiff.Elastic"
# )
# res_wt_softfluidic_vs_softelastic <- results(
#   dds_wt,
#   name = "clusterNameSoft.Fluidic"
# )

# res_wt_stiffelastic_vs_softfluidic <- tidy_res(res_wt_stiffelastic_vs_softfluidic, gene_symbols)
# res_wt_stiffelastic_vs_softelastic <- tidy_res(res_wt_stiffelastic_vs_softelastic, gene_symbols)
# res_wt_softfluidic_vs_softelastic <- tidy_res(res_wt_softfluidic_vs_softelastic, gene_symbols)

# write_res(res_wt_stiffelastic_vs_softfluidic, out_dir, "deseq2_malignant_gbmcare_wt_stiffelastic_vs_softfluidic.csv")
# write_res(res_wt_stiffelastic_vs_softelastic, out_dir, "deseq2_malignant_gbmcare_wt_stiffelastic_vs_softelastic.csv")
# write_res(res_wt_softfluidic_vs_softelastic, out_dir, "deseq2_malignant_gbmcare_wt_softfluidic_vs_softelastic.csv")

# # WT: 1 vs all -------------------------------------------------------
# groups <- c("Stiff_Elastic", "Soft_Elastic", "Soft_Fluidic")
# group_filename_labels <- c(
#   "Stiff_Elastic" = "stiffelastic",
#   "Soft_Elastic" = "softelastic",
#   "Soft_Fluidic" = "softfluidic"
# )

# wt_each_vs_all_list <- list()
# for (grp in groups) {
#   dds <- run_deseq(
#     count_mat = counts_wt,
#     meta_df = meta_wt,
#     keep_genes = keep,
#     design_formula = as.formula(paste("~ 0 + Patient +", grp))
#   )
#   res <- results(dds, name = paste0(grp, "1"))
#   res_df <- tidy_res(res, gene_symbols)
#   wt_each_vs_all_list[[grp]] <- res_df

#   write_res(
#     res_df,
#     out_dir,
#     paste0("deseq2_malignant_gbmcare_wt_", group_filename_labels[[grp]], "_vs_all.csv")
#   )
# }

# message("Malignant BayesPrism DE analyses complete.")
# message("Results saved to: ", out_dir)
