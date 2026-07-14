#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(DESeq2)
})

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_arg) == 0) {
  script_path <- normalizePath("figure_3/tcga_cgga/01_prepare_cgga.r", mustWork = FALSE)
} else {
  script_path <- normalizePath(sub("^--file=", "", file_arg[1]), mustWork = FALSE)
}
project_root <- normalizePath(file.path(dirname(script_path), "..", ".."), mustWork = TRUE)

raw_dir <- file.path(project_root, "data", "raw", "external", "cgga")
output_dir <- file.path(project_root, "data", "intermediate", "figure_3", "survival")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

clinical_325 <- read_tsv(
  file.path(raw_dir, "CGGA.mRNAseq_325_clinical.20200506.txt"),
  show_col_types = FALSE
)
clinical_325 <- as.data.frame(clinical_325)
rownames(clinical_325) <- clinical_325$CGGA_ID

clinical_693 <- read_tsv(
  file.path(raw_dir, "CGGA.mRNAseq_693_clinical.20200506.txt"),
  show_col_types = FALSE
)
clinical_693 <- as.data.frame(clinical_693)
rownames(clinical_693) <- clinical_693$CGGA_ID

rna_325 <- read_tsv(
  file.path(raw_dir, "CGGA.mRNAseq_325.Read_Counts-genes.20220620.txt"),
  show_col_types = FALSE
)
rna_325 <- as.data.frame(rna_325)
rownames(rna_325) <- rna_325$gene_name
rna_325$gene_name <- NULL
rna_325 <- as.matrix(rna_325)

rna_693 <- read_tsv(
  file.path(raw_dir, "CGGA.mRNAseq_693.Read_Counts-genes.20220620.txt"),
  show_col_types = FALSE
)
rna_693 <- as.data.frame(rna_693)
rownames(rna_693) <- rna_693$gene_name
rna_693$gene_name <- NULL
rna_693 <- as.matrix(rna_693)

dds_325 <- DESeqDataSetFromMatrix(
  countData = rna_325,
  colData = clinical_325[colnames(rna_325), ],
  design = ~ 1
)

dds_693 <- DESeqDataSetFromMatrix(
  countData = rna_693,
  colData = clinical_693[colnames(rna_693), ],
  design = ~ 1
)

saveRDS(dds_325, file.path(output_dir, "CGGA-325.rds"))
saveRDS(dds_693, file.path(output_dir, "CGGA-693.rds"))
