# env: bioinfo
suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(msigdbr)
  library(gghalves)
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(tibble)
})

source("src/plotting.R")

input_dir <- "data/intermediate/figure_3/gbm_care/IDH-WT"
intermediate_dir <- "data/intermediate/figure_6/gbm_care"
output_dir <- "outputs/results/figure_6/gbm_care/04_ssgsea_scrnaseq"
figure_dir <- "outputs/figures/figure_6/gbm_care"
dir.create(intermediate_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

counts_combined <- readRDS(file.path(input_dir, "ndGBM_umi_counts.RDS"))
meta_data <- readRDS(file.path(input_dir, "ndGBM_meta_data_reassigned.RDS"))
rownames(meta_data) <- meta_data$CellID

stopifnot(all(c("Patient", "CellType_reassigned") %in% colnames(meta_data)))
stopifnot(all(colnames(counts_combined) %in% rownames(meta_data)))

meta_data <- meta_data[colnames(counts_combined), , drop = FALSE]
stopifnot(identical(colnames(counts_combined), rownames(meta_data)))

## Reactome Gene Set ==============

signature_name <- "REACTOME_ELECTRIC_TRANSMISSION_ACROSS_GAP_JUNCTIONS"

msig_tbl <- msigdbr(
  species = "Homo sapiens",
  category = "C2",
  subcategory = "CP:REACTOME"
)

signature_genes <- msig_tbl %>%
  filter(gs_name == signature_name) %>%
  pull(gene_symbol) %>%
  unique()

if (length(signature_genes) == 0) {
  stop("Could not find signature: ", signature_name)
}

shared_genes <- intersect(signature_genes, rownames(counts_combined))
if (length(shared_genes) < 5) {
  stop(
    "Too few signature genes found in counts matrix (", length(shared_genes),
    "). Check gene naming convention."
  )
}

obj <- CreateSeuratObject(
  counts = counts_combined,
  meta.data = meta_data,
  project = "ndGBM"
)
obj <- NormalizeData(obj, verbose = FALSE)

obj <- AddModuleScore(
  object = obj,
  features = list(shared_genes),
  name = "GapJunctionScore",
  assay = DefaultAssay(obj)
)

# save as h5ad for rapids analysis
library(zellkonverter)
obj_sce <- as.SingleCellExperiment(obj)
writeH5AD(obj_sce, file.path(intermediate_dir, "ndGBM_data_reassigned.h5ad"))

cell_scores <- obj@meta.data %>%
  #rownames_to_column("CellID") %>%
  transmute(
    CellID,
    Patient,
    CellType_reassigned,
    GapJunctionScore = GapJunctionScore1
  )

patient_celltype_scores <- cell_scores %>%
  group_by(Patient, CellType_reassigned) %>%
  summarise(
    mean_score = mean(GapJunctionScore, na.rm = TRUE),
    n_cells = n(),
    .groups = "drop"
  )

celltype_comparison <- patient_celltype_scores %>%
  group_by(CellType_reassigned) %>%
  summarise(
    mean_of_patient_means = mean(mean_score, na.rm = TRUE),
    median_of_patient_means = median(mean_score, na.rm = TRUE),
    n_patients = n_distinct(Patient),
    .groups = "drop"
  ) %>%
  arrange(desc(mean_of_patient_means))

patient_winners <- patient_celltype_scores %>%
  group_by(Patient) %>%
  slice_max(order_by = mean_score, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  count(CellType_reassigned, name = "n_patients_best") %>%
  mutate(frac_patients_best = n_patients_best / sum(n_patients_best)) %>%
  arrange(desc(n_patients_best))

score_wide <- patient_celltype_scores %>%
  select(Patient, CellType_reassigned, mean_score) %>%
  pivot_wider(names_from = CellType_reassigned, values_from = mean_score)

friedman_res <- score_wide %>%
  drop_na() %>%
  {
    score_mat <- as.matrix(select(., -Patient))
    if (nrow(score_mat) >= 2 && ncol(score_mat) >= 2) {
      as_tibble(list(
        statistic = unname(friedman.test(score_mat)$statistic),
        p_value = friedman.test(score_mat)$p.value,
        n_patients_complete = nrow(score_mat),
        n_celltypes = ncol(score_mat)
      ))
    } else {
      tibble(
        statistic = NA_real_,
        p_value = NA_real_,
        n_patients_complete = nrow(score_mat),
        n_celltypes = ncol(score_mat)
      )
    }
  }

celltypes <- sort(unique(patient_celltype_scores$CellType_reassigned))
pair_list <- combn(celltypes, 2, simplify = FALSE)

pairwise_res <- map_dfr(pair_list, function(ct_pair) {
  d_sub <- patient_celltype_scores %>%
    filter(CellType_reassigned %in% ct_pair) %>%
    select(Patient, CellType_reassigned, mean_score) %>%
    pivot_wider(names_from = CellType_reassigned, values_from = mean_score) %>%
    drop_na()

  if (nrow(d_sub) < 2) {
    return(tibble(
      group1 = ct_pair[[1]],
      group2 = ct_pair[[2]],
      n_patients_paired = nrow(d_sub),
      statistic = NA_real_,
      p_value = NA_real_
    ))
  }

  test_res <- suppressWarnings(wilcox.test(d_sub[[ct_pair[[1]]]], d_sub[[ct_pair[[2]]]], paired = TRUE))
  tibble(
    group1 = ct_pair[[1]],
    group2 = ct_pair[[2]],
    n_patients_paired = nrow(d_sub),
    statistic = unname(test_res$statistic),
    p_value = test_res$p.value
  )
}) %>%
  mutate(p_adj_bh = p.adjust(p_value, method = "BH")) %>%
  arrange(p_adj_bh, p_value)

out_dir <- output_dir

write_csv(
  tibble(
    signature_name = signature_name,
    signature_genes_total = length(signature_genes),
    signature_genes_found = length(shared_genes)
  ),
  file.path(out_dir, "signature_info.csv")
)
write_csv(cell_scores, file.path(out_dir, "cell_level_scores.csv"))
write_csv(patient_celltype_scores, file.path(out_dir, "patient_celltype_mean_scores.csv"))
write_csv(celltype_comparison, file.path(out_dir, "celltype_summary.csv"))
write_csv(patient_winners, file.path(out_dir, "celltype_patient_winners.csv"))
write_csv(friedman_res, file.path(out_dir, "friedman_test.csv"))
write_csv(pairwise_res, file.path(out_dir, "pairwise_wilcoxon_paired.csv"))

plot_df <- patient_celltype_scores %>%
  left_join(
    celltype_comparison %>% select(CellType_reassigned, mean_of_patient_means),
    by = "CellType_reassigned"
  ) %>%
  mutate(CellType_reassigned = fct_reorder(CellType_reassigned, mean_of_patient_means, .desc = TRUE))

levels(plot_df$CellType_reassigned) <- c("Peri", "SMC", "VLMC", "Glioma", "OPC", "Other", "exN", "TAM", "BEC", "Astro", "inN", "T/B cell", "Oligo")

cell_level_plot_df <- cell_scores %>%
  left_join(
    celltype_comparison %>% select(CellType_reassigned, mean_of_patient_means),
    by = "CellType_reassigned"
  ) %>%
  mutate(CellType_reassigned = fct_reorder(CellType_reassigned, mean_of_patient_means, .desc = TRUE))

levels(cell_level_plot_df$CellType_reassigned) <- levels(plot_df$CellType_reassigned)

plot_summarised <- plot_df %>%
  group_by(CellType_reassigned) %>%
  summarise(
    Mean = mean(mean_score, na.rm = TRUE),
    SD = sd(mean_score, na.rm = TRUE),
    SE = SD / sqrt(sum(!is.na(mean_score))),
    .groups = "drop"
  )

celltype_levels <- levels(plot_df$CellType_reassigned)

celltype_colors <- list(
  "Astro" = "#1f77b4",
  "BEC" = "#ff7f0e",
  "exN" = "#2ca02c",
  "inN" = "#d62728",
  "T/B cell" = "#9467bd",
  "Glioma" = "#8c564b",
  "OPC" = "#e377c2",
  "Oligo" = "#bcbd22",
  "Other" = "#17becf",
  "Peri" = "#b0c4de",
  "TAM" = "#ffdab9",
  "VLMC" = "#ffa07a",
  "SMC" = "#f0e68c"
)

p <- ggplot(plot_summarised, aes(x = CellType_reassigned, y = Mean, color = CellType_reassigned, fill = CellType_reassigned)) +
  # geom_line(
  #   data = plot_df %>% group_by(Patient) %>% mutate(n_celltypes = n()) %>% filter(n_celltypes > 1) %>% ungroup(),
  #   aes(x = CellType_reassigned, y = mean_score, group = Patient),
  #   alpha = 0.05,
  #   linewidth = 0.2,
  #   position = position_nudge(x = 0.2),
  #   inherit.aes = FALSE
  # ) +
  geom_half_violin(
    data = cell_level_plot_df,
    aes(x = CellType_reassigned, y = GapJunctionScore, fill = CellType_reassigned),
    #inherit.aes = FALSE,
    position = position_dodge(3),
    side = "l",
    color = NA,
    alpha = 0.5,
    scale = "width",
    trim = TRUE
  ) +
  geom_errorbar(
    aes(ymin = Mean - SD, ymax = Mean + SD),
    width = 0.2,
    position = position_dodge(0.3)
  ) +
  geom_point(
    data = plot_df,
    aes(x = CellType_reassigned, y = mean_score, fill = CellType_reassigned),
    shape = 21,
    alpha = 0.4,
    size = 1,
    position = position_nudge(x = 0.2),
    inherit.aes = FALSE
  ) +
  geom_point(
    size = 3,
    position = position_dodge(0.3)
  ) +
  labs(
    x = NULL,
    y = "Average score"
  ) +
  theme_paper(14) +
  scale_y_continuous(limits = c(-.1, .9)) +
  theme(
    strip.background = element_rect(fill = "white", color = "white"),
    strip.text = element_text(face = "bold", size = 10),
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 10, unit = "pt")
  ) +
  scale_color_manual(values = celltype_colors, guide = "none") +
  scale_fill_manual(values = celltype_colors, guide = "none")

ggsave(
  filename = file.path(figure_dir, "celltype_comparison_plot.pdf"),
  plot = p,
  width = 4.5,
  height = 2.5
)


top_celltype <- celltype_comparison$CellType_reassigned[[1]]
message("Top cell type by mean patient-level score: ", top_celltype)


## pseudobulk signature source decomposition

# -----------------------------
# User inputs
# -----------------------------
genes <- intersect(shared_genes, rownames(obj))

sample_col <- "Sample"
celltype_col <- "CellType_reassigned"
assay_use <- "RNA"
slot_use <- "counts"

# Optional: minimum cells per sample x cell type
min_cells <- 1

# -----------------------------
# Extract sparse counts
# -----------------------------
counts <- GetAssayData(
  obj,
  assay = assay_use,
  slot = slot_use
)

# Subset to signature genes only
counts_sig <- counts[genes, , drop = FALSE]

# -----------------------------
# Metadata
# -----------------------------
meta <- obj@meta.data %>%
  rownames_to_column("cell_id") %>%
  select(cell_id, sample_id = all_of(sample_col), cell_type = all_of(celltype_col))

# Make sure metadata order matches count matrix columns
meta <- meta[match(colnames(counts_sig), meta$cell_id), ]

stopifnot(all(meta$cell_id == colnames(counts_sig)))

# -----------------------------
# Define sample x cell type groups
# -----------------------------
meta$group <- paste(meta$sample_id, meta$cell_type, sep = "___")

groups <- factor(meta$group)
group_levels <- levels(groups)

# Sparse design matrix: cells x groups
design <- sparse.model.matrix(~ 0 + groups)
colnames(design) <- group_levels

# -----------------------------
# Pseudobulk aggregation
# genes x groups
# -----------------------------
pb_sig <- counts_sig %*% design

# -----------------------------
# Count cells per group
# -----------------------------
group_ncells <- as.data.frame(table(meta$group)) %>%
  rename(group = Var1, n_cells = Freq)

# -----------------------------
# Convert pseudobulk matrix to long format
# -----------------------------
pb_df <- as.data.frame(as.matrix(pb_sig)) %>%
  rownames_to_column("gene") %>%
  pivot_longer(
    cols = -gene,
    names_to = "group",
    values_to = "count"
  ) %>%
  separate(group, into = c("sample_id", "cell_type"), sep = "___", remove = FALSE)

# Add number of cells per sample x cell type
pb_df <- pb_df %>%
  left_join(group_ncells, by = "group") %>%
  filter(n_cells >= min_cells)

transcript_contribution <- pb_df %>%
  group_by(sample_id, cell_type) %>%
  summarise(
    signature_counts = sum(count),
    n_cells = first(n_cells),
    .groups = "drop"
  ) %>%
  group_by(sample_id) %>%
  mutate(
    total_signature_counts = sum(signature_counts),
    transcript_contribution = signature_counts / total_signature_counts
  ) %>%
  ungroup()

gene_level_contribution <- pb_df %>%
  group_by(sample_id, gene) %>%
  mutate(
    total_gene_count = sum(count),
    gene_fraction = ifelse(total_gene_count > 0, count / total_gene_count, NA_real_)
  ) %>%
  ungroup()

gene_balanced_contribution <- gene_level_contribution %>%
  group_by(sample_id, cell_type) %>%
  summarise(
    median_gene_fraction = median(gene_fraction, na.rm = TRUE),
    mean_gene_fraction = mean(gene_fraction, na.rm = TRUE),
    n_detected_signature_genes = sum(count > 0),
    n_signature_genes = n_distinct(gene),
    n_cells = first(n_cells),
    .groups = "drop"
  )

cell_abundance <- meta %>%
  count(sample_id, cell_type, name = "n_cells") %>%
  group_by(sample_id) %>%
  mutate(
    total_cells = sum(n_cells),
    cell_fraction = n_cells / total_cells
  ) %>%
  ungroup()

contribution_summary <- transcript_contribution %>%
  left_join(
    gene_balanced_contribution,
    by = c("sample_id", "cell_type", "n_cells")
  ) %>%
  left_join(
    cell_abundance %>% select(sample_id, cell_type, cell_fraction),
    by = c("sample_id", "cell_type")
  ) %>%
  mutate(
    signature_counts_per_cell = signature_counts / n_cells
  )


## Plot =======

library(dplyr)
library(ggplot2)

contribution_summary$cell_type <- factor(contribution_summary$cell_type, levels = c("Pericyte", "vSMC", "VLMC", "Malignant", "OPC", "Other", "Excitatory neuron", "TAM", "Endothel", "Astrocyte", "Inhibitory neuron", "Lymphocyte", "Oligodendrocyte"), labels = c("Peri", "SMC", "VLMC", "Glioma", "OPC", "Other", "exN", "TAM", "BEC", "Astro", "inN", "T/B cell", "Oligo"))
#levels(contribution_summary$cell_type) <- c("Astro", "BEC", "exN", "inN", "T/B cell",  "Glioma", "Oligo", "OPC", "Other", "Peri", "TAM", "VLMC", "SMC")


plot_df <- contribution_summary %>%
  transmute(
    Patient = sample_id,
    CellType_reassigned = cell_type,
    transcript_contribution = mean_gene_fraction
  ) %>%
  filter(!is.na(transcript_contribution))

plot_summarised <- plot_df %>%
  group_by(CellType_reassigned) %>%
  summarise(
    Mean = mean(transcript_contribution, na.rm = TRUE),
    SD = sd(transcript_contribution, na.rm = TRUE),
    N = n(),
    .groups = "drop"
  )

# plot_summarised <- plot_summarised %>%
#   mutate(CellType_reassigned = fct_reorder(CellType_reassigned, Mean, .desc = TRUE))

plot_df <- plot_df %>%
  mutate(CellType_reassigned = factor(CellType_reassigned, levels = levels(plot_summarised$CellType_reassigned)))

p <- ggplot(
  plot_summarised,
  aes(
    x = CellType_reassigned,
    y = Mean,
    color = CellType_reassigned,
    fill = CellType_reassigned
  )
) +
  # geom_line(
  #   data = plot_df %>%
  #     group_by(Patient) %>%
  #     mutate(n_celltypes = n()) %>%
  #     filter(n_celltypes > 1) %>%
  #     ungroup(),
  #   aes(
  #     x = CellType_reassigned,
  #     y = transcript_contribution,
  #     group = Patient
  #   ),
  #   alpha = 0.08,
  #   linewidth = 0.2,
  #   position = position_nudge(x = 0.2),
  #   inherit.aes = FALSE
  # ) +
  geom_errorbar(
    aes(
      ymin = pmax(Mean - SD, 0),
      ymax = Mean + SD
    ),
    width = 0.2,
    linewidth = 0.4,
    position = position_dodge(0.3)
  ) +
  geom_point(
    data = plot_df,
    aes(
      x = CellType_reassigned,
      y = transcript_contribution,
      fill = CellType_reassigned
    ),
    shape = 21,
    color = "black",
    alpha = 0.45,
    size = 1.2,
    stroke = 0.15,
    position = position_nudge(x = 0.2),
    inherit.aes = FALSE
  ) +
  geom_point(
    size = 3,
    shape = 21,
    stroke = 0.3,
    position = position_dodge(0.3)
  ) +
  labs(
    x = NULL,
    y = "Transcript contribution"
  ) +
  theme_paper(14) +
  # scale_y_continuous(
  #   limits = c(0, NA),
  #   labels = scales::percent_format(accuracy = 1)
  # ) +
  theme(
    strip.background = element_rect(fill = "white", color = "white"),
    strip.text = element_text(face = "bold", size = 10),
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.margin = margin(t = 10, r = 10, b = 10, l = 10, unit = "pt")
  ) +
  scale_color_manual(values = celltype_colors, guide = "none") +
  scale_fill_manual(values = celltype_colors, guide = "none")


p


ggsave(
  filename = file.path(figure_dir, "transcript_contribution_celltype_comparison_plot.pdf"),
  plot = p,
  width = 4.5,
  height = 2.5
)
