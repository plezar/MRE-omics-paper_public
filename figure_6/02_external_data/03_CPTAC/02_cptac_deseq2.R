#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tidyverse)
  library(org.Hs.eg.db)
  library(DESeq2)
})

get_script_path <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg) == 0) stop("Unable to determine script path.")
  normalizePath(sub("^--file=", "", file_arg[[1]]), mustWork = TRUE)
}

script_dir <- dirname(get_script_path())
repo_root <- normalizePath(file.path(script_dir, "..", "..", ".."), mustWork = TRUE)
cptac_dir <- file.path(repo_root, "data", "raw", "external", "cptac")
intermediate_dir <- file.path(repo_root, "data", "intermediate", "figure_6", "cptac")
dir.create(intermediate_dir, recursive = TRUE, showWarnings = FALSE)

counts <- read_tsv(file.path(cptac_dir, "count_matrix_counts_matrix_unstranded.tsv.gz"), comment = "#")
sample_sheet <- read_tsv(file.path(cptac_dir, "gdc_sample_sheet.2026-01-19.tsv"), comment = "#")
clinical <- read_tsv(file.path(cptac_dir, "data_clinical_patient.txt"), comment = "#")

counts <- as.data.frame(counts)
rownames(counts) <- counts[[1]]
counts[[1]] <- NULL
counts <- as.matrix(counts)

gene_symbols <- mapIds(org.Hs.eg.db, rownames(counts), "SYMBOL", "ENSEMBL", multiVals = "first")
keep <- !is.na(gene_symbols) & gene_symbols != ""
counts <- counts[keep, , drop = FALSE]
rownames(counts) <- gene_symbols[keep]
counts <- rowsum(counts, group = rownames(counts), reorder = FALSE)

sample_sheet$`Case ID` <- vapply(strsplit(sample_sheet$`Case ID`, ", ", fixed = TRUE), `[[`, character(1), 1)
sample_sheet <- sample_sheet %>%
  left_join(clinical, by = c("Case ID" = "PATIENT_ID")) %>%
  column_to_rownames("File ID")
sample_sheet <- sample_sheet[colnames(counts), , drop = FALSE]

dds <- DESeqDataSetFromMatrix(countData = counts, colData = sample_sheet, design = ~ 1)
dds <- dds[rowSums(counts >= 10) >= 0.05 * ncol(dds), ]
dds <- DESeq(dds)
saveRDS(dds, file.path(intermediate_dir, "dds.rds"))
