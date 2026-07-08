library(tidyverse)
library(ConsensusClusterPlus)
library(circlize)
library(edgeR)
library(ComplexHeatmap)
library(colorspace)
library(RColorBrewer)

cluster_k <- 4L
max_k <- 6L

lipidomic_input <- "data/raw/lipidomics/Lipids_Normalized.csv"
annotation_input <- "data/raw/lipidomics/Lipidomics_Annotation_minimal.csv"
lipid_annotation_input <- "data/raw/lipidomics/lipid_anno.csv"
sd2a_profile_input <- "outputs/data/figure_5/SD2A_normal_profiles_median.csv"
abnormality_input <- "outputs/results/figure_5/lipidomic_abnormality_spearman.csv"

figures_dir <- "outputs/figures/figure_5"
results_dir <- "outputs/results/figure_5"
heatmap_output <- file.path(figures_dir, "lipid_cluster_ht.pdf")
cluster_output <- file.path(results_dir, "lipid_clustering.csv")

dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

read_indexed_csv <- function(path, id_col) {
  data <- read.csv(path, check.names = FALSE)
  rownames(data) <- data[[id_col]]
  data[[id_col]] <- NULL
  data
}

make_named_palette <- function(values, darken_amount = 0.2) {
  unique_values <- unique(values)
  base_palette <- setNames(rainbow(length(unique_values)), unique_values)
  darken(base_palette, amount = darken_amount)
}

run_ora <- function(cluster_labels, feature_labels, feature_colname) {
  clusters <- unique(cluster_labels)
  features <- unique(feature_labels)
  out <- vector("list", length(clusters) * length(features))
  idx <- 1L

  for (cluster in clusters) {
    for (feature in features) {
      fisher_res <- fisher.test(
        table(cluster_labels == cluster, feature_labels == feature),
        alternative = "greater"
      )
      out[[idx]] <- data.frame(
        Feature = feature,
        Cluster = cluster,
        Estimate = unname(fisher_res$estimate),
        Pval = fisher_res$p.value,
        stringsAsFactors = FALSE
      )
      idx <- idx + 1L
    }
  }

  ora_df <- do.call(rbind, out)
  names(ora_df)[names(ora_df) == "Feature"] <- feature_colname
  ora_df <- ora_df[is.finite(ora_df$Pval), , drop = FALSE]
  ora_df$P.adj <- p.adjust(ora_df$Pval)
  ora_df
}

lipidomic_dta <- read_indexed_csv(lipidomic_input, "Unnamed: 0")
lipidomic_dta <- lipidomic_dta[2:nrow(lipidomic_dta), , drop = FALSE]
lipidomic_dta[] <- lapply(lipidomic_dta, as.numeric)
lipidomic_dta <- as.data.frame(t(as.matrix(lipidomic_dta)))
rownames(lipidomic_dta) <- gsub("\\.", "-", rownames(lipidomic_dta))
rownames(lipidomic_dta) <- gsub("_", "-", rownames(lipidomic_dta))
lipidomic_dta <- log(lipidomic_dta)
lipidomic_dta <- lipidomic_dta - min(lipidomic_dta, na.rm = TRUE)
lipidomic_dta <- t(lipidomic_dta)

lipidomic_anno <- read_indexed_csv(annotation_input, "Unnamed: 0")
lipid_ftr_anno <- read_indexed_csv(lipid_annotation_input, "Lipid")
sd2a_profiles <- read_indexed_csv(sd2a_profile_input, "Feature")
sd2a_profiles[] <- lapply(sd2a_profiles, as.numeric)
abnormality_df <- read_indexed_csv(abnormality_input, "Sample")
rownames(abnormality_df) <- gsub("_", "-", rownames(abnormality_df))
abnormality_df[] <- lapply(abnormality_df, as.numeric)

x <- DGEList(
  counts = lipidomic_dta,
  samples = lipidomic_anno,
  genes = lipid_ftr_anno
)

mean(table(lipidomic_anno$Patient))
sd(table(lipidomic_anno$Patient))

cor_mat <- cor(t(x$counts), method = "spearman")
consensus_hclust <- ConsensusClusterPlus(
  cor_mat,
  maxK = max_k,
  seed = 42,
  distance = "euclidean"
)
cluster_assignments <- consensus_hclust[[cluster_k]][["consensusClass"]]

category_colors <- make_named_palette(x$genes$Category)
sd2a_region_colors <- make_named_palette(colnames(sd2a_profiles))

order_idx <- hclust(dist(cor_mat))$order
cor_mat <- cor_mat[order_idx, order_idx]
module_split <- factor(cluster_assignments[order_idx], levels = sort(unique(cluster_assignments)))

sample_group <- factor(
  x$samples$Tumortype,
  levels = c("GBM", "IDH_glioma"),
  labels = c("IDHwt", "IDHmut")
)
sample_order <- order(sample_group)
stopifnot(all(colnames(x$counts) %in% rownames(abnormality_df)))
abnormality_mat <- as.matrix(abnormality_df[colnames(x$counts), , drop = FALSE])
abnormality_mat <- abnormality_mat[sample_order, , drop = FALSE]

lipid_expr_mat <- t(scale(t(x$counts[order_idx, , drop = FALSE])))
lipid_expr_mat[is.na(lipid_expr_mat)] <- 0
lipid_expr_mat <- lipid_expr_mat[, sample_order, drop = FALSE]
sample_group <- sample_group[sample_order]

sd2a_expr_mat <- matrix(
  NA_real_,
  nrow = nrow(x$counts),
  ncol = ncol(sd2a_profiles),
  dimnames = list(rownames(x$counts), colnames(sd2a_profiles))
)
common_sd2a_features <- intersect(rownames(sd2a_profiles), rownames(x$counts))
sd2a_expr_mat[common_sd2a_features, ] <- scale(as.matrix(
  sd2a_profiles[common_sd2a_features, , drop = FALSE]
))
sd2a_expr_mat[is.nan(sd2a_expr_mat)] <- 0
sd2a_expr_mat <- sd2a_expr_mat[order_idx, , drop = FALSE]

ht_right_anno <- rowAnnotation(
  Category = x$genes$Category[order_idx],
  col = list(
    Category = category_colors
  ),
  na_col = "white",
  simple_anno_size = unit(3.5, "mm"),
  annotation_name_gp = gpar(fontsize = 9, fontface = "bold"),
  annotation_legend_param = list(
    Category = list(title = "Category")
  )
)

ht_sd2a_top_anno <- HeatmapAnnotation(
  Region = colnames(sd2a_expr_mat),
  col = list(
    Region = sd2a_region_colors
  ),
  na_col = "grey85",
  simple_anno_size = unit(3.5, "mm"),
  show_annotation_name = FALSE,
  annotation_name_gp = gpar(fontsize = 9, fontface = "bold")
)

ht_expr_bottom_anno <- HeatmapAnnotation(
  Abnormality = abnormality_mat,
  which = "column",
  col = list(
    Abnormality = colorRamp2(
      seq(0, 0.5, length.out = 256),
      heatmaply::cool_warm(256)
    )
  ),
  na_col = "white",
  simple_anno_size = unit(4, "mm"),
  gap = unit(0.5, "mm"),
  show_annotation_name = FALSE,
  annotation_legend_param = list(
    Abnormality = list(title = "Rank dist.")
  )
)

col_fun1 <- colorRamp2(
  seq(-2, 2, length.out = 500),
  viridis::cividis(500)
)

col_fun2 <- colorRamp2(
  seq(-1, 1, length.out = 256),
  heatmaply::cool_warm(256)
)

ht <- Heatmap(
  cor_mat,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_split = module_split,
  column_split = module_split,
  col = col_fun2,
  na_col = "white",
  cluster_row_slices = FALSE,
  cluster_column_slices = FALSE,
  show_row_names = FALSE,
  show_column_names = FALSE,
  show_column_dend = FALSE,
  width = unit(6.5, "cm"),
  height = unit(7, "cm"),
  show_row_dend = TRUE,
  row_dend_side = "right",
  name = "Spearman cor.",
  right_annotation = ht_right_anno,
  border = TRUE,
  heatmap_legend_param = list(at = c(-1, 0, 1))
)

ht_expr <- Heatmap(
  lipid_expr_mat,
  cluster_rows = FALSE,
  cluster_columns = TRUE,
  row_split = module_split,
  column_split = sample_group,
  width = unit(7, "cm"),
  height = unit(7, "cm"),
  col = col_fun1,
  na_col = "white",
  cluster_row_slices = FALSE,
  show_column_dend = FALSE,
  show_row_names = FALSE,
  show_column_names = FALSE,
  show_row_dend = FALSE,
  name = "Lipid expr.\nz-score",
  bottom_annotation = ht_expr_bottom_anno,
  border = TRUE
)

ht_sd2a <- Heatmap(
  sd2a_expr_mat,
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_split = module_split,
  top_annotation = ht_sd2a_top_anno,
  width = unit(1, "cm"),
  height = unit(7, "cm"),
  col = col_fun1,
  na_col = "white",
  cluster_row_slices = FALSE,
  show_column_dend = FALSE,
  show_row_names = FALSE,
  show_column_names = FALSE,
  show_row_dend = FALSE,
  name = "SD2A normal\nz-score",
  border = TRUE
)

pdf(heatmap_output, width = 13.5, height = 6.5)
draw(
  ht_expr + ht + ht_sd2a,
  heatmap_legend_side = "right",
  annotation_legend_side = "right",
  padding = unit(c(6, 6, 6, 6), "mm")
)
dev.off()

table(x$genes$Class, cluster_assignments)

class_ora <- run_ora(
  cluster_labels = cluster_assignments,
  feature_labels = x$genes$Class,
  feature_colname = "Class"
)
class_ora %>% filter(P.adj < 0.05)

category_ora <- run_ora(
  cluster_labels = cluster_assignments,
  feature_labels = x$genes$Category,
  feature_colname = "Category"
)
category_ora %>% filter(P.adj < 0.05)

x$genes$lipid_cluster <- cluster_assignments
write.csv(x$genes, cluster_output)

cat("Wrote lipid cluster heatmap:", heatmap_output, "\n")
cat("Wrote lipid cluster assignments:", cluster_output, "\n")
