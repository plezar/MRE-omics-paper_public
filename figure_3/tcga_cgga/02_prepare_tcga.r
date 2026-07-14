#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(TCGAbiolinks)
  library(readr)
  library(DESeq2)
  library(SummarizedExperiment)
})

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_arg) == 0) {
  script_path <- normalizePath("figure_3/tcga_cgga/02_prepare_tcga.r", mustWork = FALSE)
} else {
  script_path <- normalizePath(sub("^--file=", "", file_arg[1]), mustWork = FALSE)
}
project_root <- normalizePath(file.path(dirname(script_path), "..", ".."), mustWork = TRUE)

gdc_dir <- file.path(project_root, "data", "raw", "external", "tcga", "GDCdata")
output_dir <- file.path(project_root, "data", "intermediate", "figure_3", "survival")
dir.create(gdc_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cbio_meta_path <- file.path(
  project_root,
  "data",
  "raw",
  "external",
  "tcga",
  "tcga_cbioportal_data_clinical_patient.txt"
)
cbio_meta <- NULL
if (file.exists(cbio_meta_path)) {
  cbio_meta <- read_tsv(cbio_meta_path, comment = "#", show_col_types = FALSE)
}

prepare_tcga_cohort <- function(project, download_data = FALSE) {
  query <- GDCquery(
    project = project,
    data.category = "Transcriptome Profiling",
    experimental.strategy = "RNA-Seq",
    workflow.type = "STAR - Counts",
    data.type = "Gene Expression Quantification",
    sample.type = "Primary Tumor",
    access = "open"
  )

  if (download_data) {
    GDCdownload(query, directory = gdc_dir)
  }

  tcga_data <- tryCatch(
    GDCprepare(query, directory = gdc_dir, summarizedExperiment = TRUE),
    error = function(e) {
      err_msg <- conditionMessage(e)
      missing_files_err <- grepl(
        "couldn't find all the files|downloaded the samples|directory parameter is right",
        err_msg,
        ignore.case = TRUE
      )

      if (!missing_files_err) {
        stop(e)
      }

      message(
        "Missing local files for ", project,
        ". Running GDCdownload() then retrying GDCprepare()."
      )
      GDCdownload(query, directory = gdc_dir)
      GDCprepare(query, directory = gdc_dir, summarizedExperiment = TRUE)
    }
  )
  count_matrix <- assay(tcga_data, "unstranded")

  rownames(count_matrix) <- sub("\\..*$", "", rownames(count_matrix))
  count_matrix <- rowsum(count_matrix, group = rownames(count_matrix), reorder = FALSE)

  gene_metadata <- as.data.frame(rowData(tcga_data))
  coldata <- as.data.frame(colData(tcga_data))
  coldata$OS_event <- coldata$vital_status != "Alive"
  coldata$OS_days <- ifelse(
    coldata$OS_event,
    coldata$days_to_death,
    coldata$days_to_last_follow_up
  )

  if (!is.null(cbio_meta)) {
    cbio_progression <- as.data.frame(cbio_meta[, c("PATIENT_ID", "DFS_STATUS", "DFS_MONTHS")])
    cbio_progression <- cbio_progression[!duplicated(cbio_progression$PATIENT_ID), , drop = FALSE]
    rownames(cbio_progression) <- cbio_progression$PATIENT_ID

    patient_id <- substr(rownames(coldata), 1, 12)
    match_idx <- match(patient_id, cbio_progression$PATIENT_ID)

    coldata$PATIENT_ID <- patient_id
    coldata$DFS_STATUS <- cbio_progression$DFS_STATUS[match_idx]
    coldata$DFS_MONTHS <- suppressWarnings(as.numeric(cbio_progression$DFS_MONTHS[match_idx]))
    coldata$PFS_status <- coldata$DFS_STATUS
    coldata$PFS_months <- coldata$DFS_MONTHS
    coldata$PFS_event <- ifelse(
      is.na(coldata$PFS_status),
      NA,
      grepl("^1:", coldata$PFS_status)
    )
  }

  dds <- DESeqDataSetFromMatrix(
    countData = count_matrix,
    colData = coldata,
    design = ~ 1
  )

  saveRDS(dds, file.path(output_dir, paste0(project, ".rds")))
  saveRDS(gene_metadata, file.path(output_dir, paste0(project, "_gene_metadata.rds")))
}

invisible(lapply(c("TCGA-GBM", "TCGA-LGG"), prepare_tcga_cohort, download_data = FALSE))
