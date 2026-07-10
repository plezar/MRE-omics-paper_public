# env: bioinfo
suppressPackageStartupMessages({
  library(BayesPrism)
  library(Matrix)
  library(httpgd)
  library(edgeR)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(tidyverse)
})

run_reference_qc <- function(sc_counts, cell_type_labels, cell_state_labels) {
  qc_dir <- "outputs/figures/figure_3/gbm_care/IDH-WT/qc"
  dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)

  pdf(
    file.path(qc_dir, "cell_state_correlation.pdf"),
    width = 7,
    height = 7
  )
  plot.cor.phi(
    input = t(sc_counts),
    input.labels = cell_state_labels,
    title = "cell state correlation",
    cexRow = 1,
    cexCol = 1,
    margins = c(6, 6)
  )
  dev.off()

  pdf(file.path(qc_dir, "outlier_genes.pdf"), width = 7, height = 7)
  sc_stat <- plot.scRNA.outlier(
    input = t(sc_counts),
    cell.type.labels = cell_type_labels,
    species = "hs",
    return.raw = TRUE
  )
  dev.off()

  gene_filter <- (
    sc_stat$Rb |
      sc_stat$Mrp |
      sc_stat$other_Rb |
      sc_stat$chrM |
      sc_stat$MALAT1 |
      sc_stat$chrX |
      sc_stat$chrY |
      sc_stat$act |
      sc_stat$hb
  )

  sc_counts_filtered <- sc_counts[!gene_filter, ]
  sc_counts_filtered_pc <- select.gene.type(
    t(sc_counts_filtered),
    gene.type = "protein_coding"
  )

  sc_counts_t <- t(sc_counts)
  diff_exp_stat <- get.exp.stat(
    sc.dat = sc_counts_t[, colSums(sc_counts_t > 0) > 3],
    cell.type.labels = as.character(cell_type_labels),
    cell.state.labels = as.character(cell_state_labels),
    pseudo.count = 0.1,
    cell.count.cutoff = 50,
    n.cores = 9
  )

  sc_counts_filtered_pc_sig <- select.marker(
    sc.dat = sc_counts_filtered_pc,
    stat = diff_exp_stat,
    pval.max = 0.01,
    lfc.min=0.1
  )

  sc_counts_filtered_pc_sig
}

prepare_bulk_rna <- function() {
  total_rna <- read.csv(
    "data/raw/transcriptomics/totalRNA_ComBat_corrected.csv",
    row.names = 1
  )
  colnames(total_rna) <- gsub("\\.", "-", colnames(total_rna))

  anno_rna <- read.csv(
    "data/raw/transcriptomics/Anno_RNA_CLEAN_minimal.csv",
    row.names = 1
  )
  anno_rna$Sample <- rownames(anno_rna)

  # IDHwt only (GBM); exclude IDHmut (IDH_glioma)
  keep_samples <- rownames(anno_rna)[anno_rna$Tumortype == "GBM"]
  keep_samples <- keep_samples[keep_samples %in% colnames(total_rna)]
  total_rna <- total_rna[, keep_samples, drop = FALSE]
  anno_rna <- anno_rna[keep_samples, , drop = FALSE]

  mapped <- AnnotationDbi::mapIds(
    org.Hs.eg.db,
    keys = rownames(total_rna),
    column = "SYMBOL",
    keytype = "ENTREZID",
    multiVals = "first"
  )

  symbols <- unname(mapped[rownames(total_rna)])
  missing_symbols <- is.na(symbols) | symbols == ""
  symbols[missing_symbols] <- rownames(total_rna)[missing_symbols]

  total_rna_sym <- rowsum(
    as.matrix(total_rna),
    group = symbols,
    reorder = FALSE
  )

  dge <- DGEList(counts = total_rna_sym, samples = anno_rna)
  keep_gene <- filterByExpr(dge)

  list(
    mixture = t(total_rna_sym)[, keep_gene],
    dge = dge
  )
}

run_bayesprism <- function(reference_counts, mixture, cell_type_labels, cell_state_labels, n_cores) {
  prism_obj <- new.prism(
    reference = reference_counts,
    mixture = mixture,
    input.type = "count.matrix",
    cell.type.labels = cell_type_labels,
    cell.state.labels = cell_state_labels,
    key = "Malignant",
    outlier.cut = 0.01,
    outlier.fraction = 0.1
  )

  run.prism(prism = prism_obj, n.cores = n_cores)
}

main <- function() {
  message("Running BayesPrism for GBM-CARE")

  input_dir <- "data/intermediate/figure_3/gbm_care/IDH-WT"
  output_dir <- "data/intermediate/figure_3/gbm_care/IDH-WT"
  counts_combined <- readRDS(file.path(input_dir, "ndGBM_umi_counts.RDS"))
  meta_data <- readRDS(file.path(input_dir, "ndGBM_meta_data_reassigned.RDS"))

  # THIS IS FOR TESTING PURPOSES ONLY - SUBSET TO 4000 CELLS
  #sample_idx <- sample(1:ncol(counts_combined), 4000)
  #meta_data <- meta_data[sample_idx,]
  #counts_combined <- counts_combined[, sample_idx]

  reference_counts <- run_reference_qc(
    sc_counts = counts_combined,
    cell_type_labels = meta_data$CellType_reassigned,
    cell_state_labels = meta_data$State
  )

  bulk <- prepare_bulk_rna()
  bp_res <- run_bayesprism(
    reference_counts = reference_counts,
    mixture = bulk$mixture,
    cell_type_labels = meta_data$CellType_reassigned,
    cell_state_labels = meta_data$State,
    n_cores = 1
  )

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  output_path <- file.path(output_dir, "BayesPrism_res_GBM-CARE_reannotated.rds")
  saveRDS(bp_res, output_path)
  message("Saved BayesPrism result to: ", output_path)
  gc()

  cell_state_labels <- if_else(
    meta_data$CellType == "Malignant",
    meta_data$State,
    meta_data$CellType
  )

  bp_res <- run_bayesprism(
    reference_counts = reference_counts,
    mixture = bulk$mixture,
    cell_type_labels = meta_data$CellType,
    cell_state_labels = cell_state_labels,
    n_cores = 1
  )

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  output_path <- file.path(output_dir, "BayesPrism_res_GBM-CARE.rds")
  saveRDS(bp_res, output_path)
  message("Saved BayesPrism result to: ", output_path)
}

main()
