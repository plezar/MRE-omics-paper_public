#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(optparse)
})

option_list <- list(
  make_option(c("-i", "--input_dir"), type = "character", default = ".",
              help = "Directory containing GDC UUID folders", metavar = "path"),
  make_option(c("-o", "--out_prefix"), type = "character", default = "GDC",
              help = "Prefix for output files", metavar = "prefix"),
  make_option(c("-c", "--count_col"), type = "character", default = "unstranded",
              help = "Which counts column to use: unstranded | stranded_first | stranded_second", metavar = "col"),
  make_option(c("--strip_version"), action = "store_true", default = TRUE,
              help = "Strip Ensembl version suffix from gene_id (default TRUE)"),
  make_option(c("--min_genes"), type = "integer", default = 10000,
              help = "Skip files with fewer than this many genes after filtering (default 10000)")
)

opt <- parse_args(OptionParser(option_list = option_list))
input_dir <- normalizePath(opt$input_dir, mustWork = TRUE)

if (!opt$count_col %in% c("unstranded", "stranded_first", "stranded_second")) {
  stop("Invalid --count_col. Choose: unstranded | stranded_first | stranded_second")
}

files <- list.files(
  path = input_dir,
  pattern = "rna_seq\\.augmented_star_gene_counts\\.tsv$",
  recursive = TRUE,
  full.names = TRUE
)
if (length(files) == 0) {
  stop("No files matching '*rna_seq.augmented_star_gene_counts.tsv' found under input_dir.")
}

read_one_counts <- function(file_path, count_col, strip_version) {
  dt <- suppressWarnings(fread(file_path, sep = "\t", header = TRUE))
  needed <- c("gene_id", count_col)
  if (!all(needed %in% colnames(dt))) {
    stop("Missing expected columns in file: ", file_path)
  }
  dt <- dt[!grepl("^N_", gene_id)]
  dt[[count_col]] <- as.numeric(dt[[count_col]])
  if (strip_version) {
    dt[, gene_id := sub("\\..*$", "", gene_id)]
  }
  counts <- dt[[count_col]]
  names(counts) <- dt$gene_id
  counts
}

uuid_dirs <- basename(dirname(files))
sample_ids <- uuid_dirs
if (any(duplicated(sample_ids))) {
  sample_ids <- make.unique(sample_ids, sep = "_")
}

manifest <- data.table(sample_id = sample_ids, uuid_dir = uuid_dirs, file_path = files)
counts_list <- vector("list", length(files))
names(counts_list) <- manifest$sample_id
kept <- rep(TRUE, length(files))
n_skipped <- 0L

for (i in seq_along(files)) {
  counts <- tryCatch(
    read_one_counts(files[[i]], opt$count_col, opt$strip_version),
    error = function(e) {
      message("Skipping ", files[[i]], ": ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(counts) || length(counts) < opt$min_genes) {
    kept[[i]] <- FALSE
    n_skipped <- n_skipped + 1L
  } else {
    counts_list[[i]] <- counts
  }
}

if (all(!kept)) stop("All files were skipped; nothing to combine.")
manifest <- manifest[kept]
counts_list <- counts_list[kept]
names(counts_list) <- manifest$sample_id

all_genes <- sort(unique(unlist(lapply(counts_list, names), use.names = FALSE)))
mat <- matrix(0, nrow = length(all_genes), ncol = length(counts_list),
              dimnames = list(all_genes, names(counts_list)))
for (j in seq_along(counts_list)) {
  mat[names(counts_list[[j]]), j] <- counts_list[[j]]
}

out_counts <- paste0(opt$out_prefix, "_counts_matrix_", opt$count_col, ".tsv.gz")
out_manifest <- paste0(opt$out_prefix, "_sample_manifest.tsv")
fwrite(data.table(gene_id = rownames(mat), mat), out_counts, sep = "\t")
fwrite(manifest, out_manifest, sep = "\t")
message("Kept ", nrow(manifest), " samples; skipped ", n_skipped, ".")
