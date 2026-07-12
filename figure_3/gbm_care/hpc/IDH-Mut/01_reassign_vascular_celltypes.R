# env: bioinfo
suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
})

input_dir <- "data/intermediate/figure_3/gbm_care/IDH-Mut"
gene_sets_dir <- "data/raw/transcriptomics/gene_sets"
out_dir <- file.path("outputs/results/figure_3/gbm_care/IDH-Mut/04_mural_sig_scoring")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

counts_combined <- readRDS(file.path(input_dir, "ndGlioma_umi_counts.RDS"))
meta_data <- readRDS(file.path(input_dir, "ndGlioma_meta_data.RDS"))

meta_data$Patient  <- substr(meta_data$care_id, 1, nchar(meta_data$care_id) - 2)

stopifnot(all(c("Patient", "CellType") %in% colnames(meta_data)))
stopifnot(all(colnames(counts_combined) %in% rownames(meta_data)))

meta_data <- meta_data[colnames(counts_combined), , drop = FALSE]
stopifnot(identical(colnames(counts_combined), rownames(meta_data)))

vascular_atlas_gene_sets <- readRDS(file.path(gene_sets_dir, "VascularAtlas_GeneSets.rds"))
vascular_atlas_gene_sets <- vascular_atlas_gene_sets[c("Meningeal Fibroblast", "Perivascular Fibroblast", "Pericyte", "SMC")]

obj <- CreateSeuratObject(
  counts = counts_combined,
  meta.data = meta_data,
  project = "ndGlioma"
)
obj <- NormalizeData(obj, verbose = FALSE)

vascular_gene_sets_filtered <- vascular_atlas_gene_sets %>%
  imap(function(genes, set_name) {
    intersect(unique(genes), rownames(obj))
  }) %>%
  discard(~ length(.x) < 5)

if (length(vascular_gene_sets_filtered) == 0) {
  stop("No Vascular Atlas gene sets have at least 5 genes present in the expression matrix.")
}

obj <- AddModuleScore(
  object = obj,
  features = vascular_gene_sets_filtered,
  name = "VascularAtlasScore",
  assay = DefaultAssay(obj)
)

vascular_score_cols <- paste0("VascularAtlasScore", seq_along(vascular_gene_sets_filtered))
vascular_col_map <- tibble(
  score_col = vascular_score_cols,
  Signature = names(vascular_gene_sets_filtered)
)

vascular_cell_scores <- obj@meta.data %>%
  rownames_to_column("CellID_row") %>%
  mutate(CellID = if ("CellID" %in% colnames(.)) CellID else CellID_row) %>%
  select(CellID, Patient, CellType, all_of(vascular_score_cols)) %>%
  pivot_longer(cols = all_of(vascular_score_cols), names_to = "score_col", values_to = "score") %>%
  left_join(vascular_col_map, by = "score_col") %>%
  select(CellID, Patient, CellType, Signature, score)

vascular_patient_celltype_scores <- vascular_cell_scores %>%
  group_by(Signature, Patient, CellType) %>%
  summarise(
    mean_score = mean(score, na.rm = TRUE),
    n_cells = n(),
    .groups = "drop"
  )

vascular_celltype_comparison <- vascular_patient_celltype_scores %>%
  group_by(Signature, CellType) %>%
  summarise(
    mean_of_patient_means = mean(mean_score, na.rm = TRUE),
    median_of_patient_means = median(mean_score, na.rm = TRUE),
    n_patients = n_distinct(Patient),
    .groups = "drop"
  ) %>%
  arrange(Signature, desc(mean_of_patient_means))

pericyte_obj <- subset(obj, subset = CellType == "Mural")

if (ncol(pericyte_obj) < 20) {
  stop("Too few Mural cells for clustering: ", ncol(pericyte_obj))
}

set.seed(123)
pericyte_obj <- FindVariableFeatures(pericyte_obj, verbose = FALSE)
pericyte_obj <- ScaleData(pericyte_obj, verbose = FALSE)
pericyte_obj <- RunPCA(pericyte_obj, verbose = FALSE)
pericyte_obj <- FindNeighbors(pericyte_obj, dims = 1:20, verbose = FALSE)
pericyte_obj <- FindClusters(pericyte_obj, resolution = 0.3, verbose = FALSE)
pericyte_obj <- RunUMAP(pericyte_obj, dims = 1:20, verbose = FALSE)

pericyte_cluster_scores <- pericyte_obj@meta.data %>%
  rownames_to_column("CellID_row") %>%
  mutate(
    CellID = if ("CellID" %in% colnames(.)) CellID else CellID_row,
    Cluster = seurat_clusters
  ) %>%
  select(CellID, Patient, Cluster, all_of(vascular_score_cols)) %>%
  pivot_longer(cols = all_of(vascular_score_cols), names_to = "score_col", values_to = "score") %>%
  left_join(vascular_col_map, by = "score_col") %>%
  select(CellID, Patient, Cluster, Signature, score)

pericyte_cluster_summary <- pericyte_cluster_scores %>%
  group_by(Cluster, Signature) %>%
  summarise(
    mean_score = mean(score, na.rm = TRUE),
    median_score = median(score, na.rm = TRUE),
    n_cells = n(),
    n_patients = n_distinct(Patient),
    .groups = "drop"
  ) %>%
  arrange(Cluster, desc(mean_score))

pericyte_cluster_sizes <- pericyte_obj@meta.data %>%
  rownames_to_column("CellID_row") %>%
  mutate(
    CellID = if ("CellID" %in% colnames(.)) CellID else CellID_row,
    Cluster = seurat_clusters
  ) %>%
  count(Cluster, Patient, name = "n_cells")

# write_csv(vascular_cell_scores, file.path(out_dir, "vascular_atlas_cell_level_scores.csv"))
# write_csv(vascular_patient_celltype_scores, file.path(out_dir, "vascular_atlas_patient_celltype_mean_scores.csv"))
# write_csv(vascular_celltype_comparison, file.path(out_dir, "vascular_atlas_celltype_summary.csv"))
# write_csv(pericyte_cluster_scores, file.path(out_dir, "pericyte_cluster_cell_level_scores.csv"))
# write_csv(pericyte_cluster_summary, file.path(out_dir, "pericyte_cluster_signature_summary.csv"))
# write_csv(pericyte_cluster_sizes, file.path(out_dir, "pericyte_cluster_sizes_by_patient.csv"))

vascular_plot_df <- vascular_patient_celltype_scores %>%
  left_join(
    vascular_celltype_comparison %>% select(Signature, CellType, mean_of_patient_means),
    by = c("Signature", "CellType")
  ) %>%
  group_by(Signature) %>%
  mutate(CellType = fct_reorder(CellType, mean_of_patient_means, .desc = TRUE)) %>%
  ungroup()

p_vascular <- ggplot(vascular_plot_df, aes(x = CellType, y = mean_score)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.25) +
  geom_point(aes(color = Patient), size = 1.5, alpha = 0.8, position = position_jitter(width = 0.15)) +
  stat_summary(fun = mean, geom = "point", shape = 18, size = 2.8, color = "black") +
  facet_wrap(~ Signature, scales = "free_y") +
  labs(
    title = "Vascular Atlas signature module scores by cell type",
    subtitle = "Patient-level average Seurat module score",
    x = "Cell type",
    y = "Average module score within patient"
  ) +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(
  filename = file.path(out_dir, "vascular_atlas_celltype_comparison_plot.pdf"),
  plot = p_vascular,
  width = 14,
  height = 8
)

p_pericyte_umap <- DimPlot(pericyte_obj, reduction = "umap", group.by = "seurat_clusters", label = TRUE) +
  labs(title = "Pericyte subclusters")

ggsave(
  filename = file.path(out_dir, "pericyte_cluster_umap.pdf"),
  plot = p_pericyte_umap,
  width = 7,
  height = 6
)

pericyte_cluster_plot_df <- pericyte_cluster_summary %>%
  group_by(Signature) %>%
  mutate(Cluster = fct_reorder(as.factor(Cluster), mean_score, .desc = TRUE)) %>%
  ungroup()

p_pericyte_scores <- ggplot(pericyte_cluster_plot_df, aes(x = Cluster, y = mean_score, fill = Cluster)) +
  geom_col(width = 0.75, show.legend = FALSE) +
  facet_wrap(~ Signature, scales = "free_y") +
  labs(
    title = "Pericyte subcluster average mural signature scores",
    x = "Pericyte cluster",
    y = "Average module score"
  ) +
  theme_classic(base_size = 12)

ggsave(
  filename = file.path(out_dir, "pericyte_cluster_signature_scores.pdf"),
  plot = p_pericyte_scores,
  width = 12,
  height = 8
)

all_markers <- FindAllMarkers(
  pericyte_obj,
  group.by = "seurat_clusters",
  only.pos = TRUE,
  logfc.threshold = 0.25,
  min.pct = 0.1
)

top50_markers <- all_markers %>%
  group_by(cluster) %>%
  slice_min(order_by = p_val_adj, n = 50, with_ties = FALSE) %>%
  arrange(cluster, p_val_adj) %>%
  ungroup()

write_csv(all_markers, file.path(out_dir, "pericyte_cluster_all_markers.csv"))
write_csv(top50_markers, file.path(out_dir, "pericyte_cluster_top50_markers.csv"))

## Assign to new types

pericyte_reassigned_labels <- pericyte_obj@meta.data %>%
  rownames_to_column("CellID_row") %>%
  mutate(
    CellID = if ("CellID" %in% colnames(.)) CellID else CellID_row,
    Cluster = as.character(seurat_clusters),
    MuralSubtype = case_when(
      Cluster == "0" ~ "Pericyte",
      Cluster == "1" ~ "VLMC",
      Cluster == "2" ~ "VLMC",
      Cluster == "3" ~ "Pericyte",
      Cluster == "4" ~ "Unresolved",
      Cluster == "5" ~ "vSMC",
      Cluster == "6" ~ "VLMC",
      Cluster == "7" ~ "Unresolved",
      Cluster == "8" ~ "VLMC"
    )
  ) %>%
  select(CellID, Patient, Cluster, MuralSubtype)


p <- DotPlot(
  pericyte_obj,
  features = c(
    # Myeloid / macrophages
    "PTPRC", "CD163", "MSR1", "SLC11A1", "SYK",

    # Vascular smooth muscle / contractile mural cells
    "ACTA2", "NOTCH3", "CALD1", "CARMN", "PRKG1",

    # Pericytes
    "RGS5", "PDGFRB", "CSPG4", "GJC1", "SLCO1C1",

    # FAP+ matrix fibroblasts / CAF-like fibroblasts
    "FAP", "COL1A1", "ISLR", "FBLN1", "CTHRC1",

    # POSTN+ activated fibroblasts
    "POSTN", "ABI3BP", "TWIST1", "MEOX2", "FBLN7",

    # Endothelial cells
    "PECAM1", "CDH5", "KDR", "FLT1", "ERG"
  )
) + RotatedAxis()

ggsave(
  filename = file.path(out_dir, "vascular_atlas_celltype_comparison_dotplot.pdf"),
  plot = p,
  width = 9,
  height = 3
)

meta_data_reassigned <- meta_data %>%
  left_join(pericyte_reassigned_labels, by = c("CellID", "Patient")) %>%
  mutate(
    MuralSubtype = if_else(CellType == "Mural", MuralSubtype, NA_character_),
    CellType_reassigned = case_when(
      CellType == "Mural" & !is.na(MuralSubtype) ~ MuralSubtype,
      TRUE ~ CellType
    ),
    State = coalesce(State, CellType_reassigned)
  )

write_csv(pericyte_reassigned_labels, file.path(out_dir, "pericyte_reassigned_labels.csv"))
write_csv(
  meta_data_reassigned,
  file.path(out_dir, "meta_data_reassigned_celltypes.csv")
)
saveRDS(meta_data_reassigned, file.path(input_dir, "ndGlioma_meta_data_reassigned.RDS"))
