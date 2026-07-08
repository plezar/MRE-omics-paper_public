#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(MSnbase)
  library(missForest)
  library(doParallel)
  library(vsn)
})

repo_root <- getwd()
if (!dir.exists(file.path(repo_root, "src"))) {
  repo_root <- dirname(repo_root)
}

input_path <- file.path(repo_root, "data", "raw", "proteomics", "RAWProteomicMSnbase_remapped.rds")
figure_dir <- file.path(repo_root, "outputs", "figures", "figure_4")
data_dir <- file.path(repo_root, "outputs", "results", "figure_4")

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

res <- readRDS(input_path)

# Missing values imputation ---------------------------------------------

pdf(file.path(figure_dir, "NA_values.pdf"), width = 4, height = 4)
hist(rowMeans(is.na(res)), breaks = 20, xlab = "% row (ftrs) missing", xlim = c(0, 1))
abline(v = 0.5, col = "red", lwd = 2, lty = 2)
dev.off()

res <- filterNA(res, pNA = 0.5)

registerDoParallel(cores = 8)
set.seed(42)
imputed_res <- missForest(exprs(res), parallelize = "variables")

res_imputed <- res
exprs(res_imputed) <- imputed_res$ximp

# VSN normalization ------------------------------------------------------

res_imputed_norm <- normalise(res_imputed, "vsn")

exprs_norm <- exprs(res_imputed_norm)
pca_res <- prcomp(t(exprs_norm), scale. = FALSE)

tumor_type <- phenoData(res_imputed_norm)$TumorType
tumor_type <- as.factor(tumor_type)
cols <- rainbow(length(levels(tumor_type)))[tumor_type]

pdf(file.path(figure_dir, "PCA_Proteomics.pdf"), width = 8, height = 8)
plot(
  pca_res$x[, 1],
  pca_res$x[, 2],
  xlab = "PC1",
  ylab = "PC2",
  pch = 19,
  col = cols
)
text(
  pca_res$x[, 1],
  pca_res$x[, 2],
  labels = phenoData(res_imputed_norm)$Sample,
  pos = 3,
  cex = 0.7
)
legend(
  "topright",
  legend = levels(tumor_type),
  col = rainbow(length(levels(tumor_type))),
  pch = 19
)
dev.off()

# Quantile normalization -------------------------------------------------

res_imputed_qnorm <- normalise(res_imputed, "quantiles")

exprs_norm <- log10(exprs(res_imputed_qnorm))
pca_res <- prcomp(t(exprs_norm), scale. = FALSE)

tumor_type <- phenoData(res_imputed_qnorm)$TumorType
tumor_type <- as.factor(tumor_type)
cols <- rainbow(length(levels(tumor_type)))[tumor_type]

pdf(file.path(figure_dir, "PCA_Qnorm_Proteomics.pdf"), width = 8, height = 8)
plot(
  pca_res$x[, 1],
  pca_res$x[, 2],
  xlab = "PC1",
  ylab = "PC2",
  pch = 19,
  col = cols
)
text(
  pca_res$x[, 1],
  pca_res$x[, 2],
  labels = phenoData(res_imputed_qnorm)$Sample,
  pos = 3,
  cex = 0.7
)
legend(
  "topright",
  legend = levels(tumor_type),
  col = rainbow(length(levels(tumor_type))),
  pch = 19
)
dev.off()

saveRDS(res_imputed_qnorm, file.path(data_dir, "ProteomicMSnbaseImputedQuantileNorm.rds"))
saveRDS(res_imputed_norm, file.path(data_dir, "ProteomicMSnbaseImputedNorm.rds"))
saveRDS(res_imputed, file.path(data_dir, "ProteomicMSnbaseImputed.rds"))
