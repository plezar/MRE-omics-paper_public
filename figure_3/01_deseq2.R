#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(DESeq2)
  library(tidyverse)
  library(org.Hs.eg.db)
})

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_arg) == 0) {
  script_path <- normalizePath("figure_3/01_deseq2.R", mustWork = FALSE)
} else {
  script_path <- normalizePath(sub("^--file=", "", file_arg[1]), mustWork = FALSE)
}
project_root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)

source(file.path(project_root, "src", "plotting.R"))

results_dir <- file.path(project_root, "outputs", "results", "figure_3")
figures_dir <- file.path(project_root, "outputs", "figures", "figure_3")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

# Preprocessing -----------------------------------

mre_clusters <- read.csv(file.path(project_root, "outputs", "results", "figure_2", "MRE_clusters.csv"), row.names = 1)
total_rna <- read.csv(file.path(project_root, "data", "raw", "transcriptomics", "totalRNA_ComBat_corrected.csv"), row.names = 1)
colnames(total_rna) <- gsub("\\.", "-", colnames(total_rna))

anno_rna_dta <- read.csv(file.path(project_root, "data", "raw", "transcriptomics", "Anno_RNA_CLEAN_minimal.csv"), row.names = 1)
anno_rna_dta$Sample <- rownames(anno_rna_dta)

anno_rna_dta <- anno_rna_dta %>%
  left_join(mre_clusters, by = "Sample")

anno_rna_dta <- anno_rna_dta %>%
  filter(!is.na(cluster_name), Sample %in% colnames(total_rna))
total_rna <- total_rna[, anno_rna_dta$Sample]
anno_rna_dta$cluster_name <- factor(anno_rna_dta$cluster_name, levels = c("Soft-Elastic", "Soft-Fluidic", "Stiff-Elastic"))

anno_rna_dta %>%
  mutate(dummy = "1", clusterName = cluster_name) %>%
  pivot_wider(names_from = cluster_name, values_from = dummy, values_fill = "0") -> anno_rna_dta
colnames(anno_rna_dta) <- gsub("-", "_", colnames(anno_rna_dta))
anno_rna_dta$Patient <- factor(anno_rna_dta$Patient)

# gene-level filtering
keep <- rowSums(total_rna >= 10) >= min(table(anno_rna_dta$clusterName))

# symbol to entrez mapping
gene_symbols <- mapIds(
  org.Hs.eg.db,
  keys = rownames(total_rna)[keep],
  column = "SYMBOL",
  keytype = "ENTREZID",
  multiVals = "first"
)

# All samples -----------------------------------

dds <- DESeqDataSetFromMatrix(
  countData = total_rna,
  colData = anno_rna_dta,
  design = ~ 0 + Patient + clusterName
)
dds <- dds[keep, ]
dds <- estimateSizeFactors(dds)
dds <- DESeq(dds)
saveRDS(dds, file.path(results_dir, "dds.rds"))

# IDH WT -----------------------------------------------------------

total_rna_wt <- total_rna[, anno_rna_dta$Tumortype == "GBM"]
meta_dta_wt <- anno_rna_dta[anno_rna_dta$Tumortype == "GBM", ]

## 1 vs 1 ------------------------------------------------------------

dds <- DESeqDataSetFromMatrix(
  countData = total_rna_wt,
  colData = meta_dta_wt,
  design = ~ 0 + Patient + clusterName
)
dds <- dds[keep, ]
dds <- estimateSizeFactors(dds)
dds <- DESeq(dds)
vsd <- vst(dds)

res_wt_stiffelastic_vs_softfluidic <- results(dds, contrast = c("clusterName", "Stiff.Elastic", "Soft.Fluidic"))
res_wt_stiffelastic_vs_softelastic <- results(dds, name = "clusterNameStiff.Elastic")
res_wt_softfluidic_vs_softelastic <- results(dds, name = "clusterNameSoft.Fluidic")

res_wt_stiffelastic_vs_softfluidic$symbol <- gene_symbols
res_wt_stiffelastic_vs_softelastic$symbol <- gene_symbols
res_wt_softfluidic_vs_softelastic$symbol <- gene_symbols

res_wt_stiffelastic_vs_softfluidic <- as.data.frame(res_wt_stiffelastic_vs_softfluidic) %>% arrange(padj) %>% drop_na(padj)
res_wt_stiffelastic_vs_softelastic <- as.data.frame(res_wt_stiffelastic_vs_softelastic) %>% arrange(padj) %>% drop_na(padj)
res_wt_softfluidic_vs_softelastic <- as.data.frame(res_wt_softfluidic_vs_softelastic) %>% arrange(padj) %>% drop_na(padj)

write.csv(res_wt_stiffelastic_vs_softfluidic, file.path(results_dir, "deseq2_wt_stiffelastic_vs_softfluidic.csv"))
write.csv(res_wt_stiffelastic_vs_softelastic, file.path(results_dir, "deseq2_wt_stiffelastic_vs_softelastic.csv"))
write.csv(res_wt_softfluidic_vs_softelastic, file.path(results_dir, "deseq2_wt_softfluidic_vs_softelastic.csv"))

## 1 vs all ------------------------------------------------------------

groups <- c("Stiff_Elastic", "Soft_Elastic", "Soft_Fluidic")
group_filename_labels <- c(
  "Stiff_Elastic" = "stiffelastic",
  "Soft_Elastic" = "softelastic",
  "Soft_Fluidic" = "softfluidic"
)

wt_each_vs_all_list <- list()
for (grp in groups) {
  message("Running DESeq2 for: ", grp)

  dds <- DESeqDataSetFromMatrix(
    countData = total_rna_wt,
    colData = meta_dta_wt,
    design = as.formula(paste("~ 0 + Patient +", grp))
  )

  dds <- dds[keep, ]
  dds <- estimateSizeFactors(dds)
  dds <- DESeq(dds)
  vsd <- vst(dds)

  res <- results(dds, name = paste0(grp, "1"))
  res$symbol <- gene_symbols
  res_df <- as.data.frame(res) %>%
    arrange(padj) %>%
    drop_na(padj)

  outfn <- file.path(results_dir, paste0("deseq2_wt_", group_filename_labels[[grp]], "_vs_all.csv"))
  wt_each_vs_all_list[[grp]] <- res_df
  write.csv(res_df, outfn, row.names = TRUE)
}

# IDH MUT -----------------------------------------------------------

total_rna_mut <- total_rna[, anno_rna_dta$Tumortype == "IDH_glioma"]
meta_dta_mut <- anno_rna_dta[anno_rna_dta$Tumortype == "IDH_glioma", ]

## 1 vs 1 ------------------------------------------------------------

dds <- DESeqDataSetFromMatrix(
  countData = total_rna_mut,
  colData = meta_dta_mut,
  design = ~ 0 + Patient + clusterName
)
dds <- dds[keep, ]
dds <- estimateSizeFactors(dds)
dds <- DESeq(dds)
vsd <- vst(dds)

res_mut_stiffelastic_vs_softfluidic <- results(dds, contrast = c("clusterName", "Stiff.Elastic", "Soft.Fluidic"))
res_mut_stiffelastic_vs_softelastic <- results(dds, name = "clusterNameStiff.Elastic")
res_mut_softfluidic_vs_softelastic <- results(dds, name = "clusterNameSoft.Fluidic")

res_mut_stiffelastic_vs_softfluidic$symbol <- gene_symbols
res_mut_stiffelastic_vs_softelastic$symbol <- gene_symbols
res_mut_softfluidic_vs_softelastic$symbol <- gene_symbols

res_mut_stiffelastic_vs_softfluidic <- as.data.frame(res_mut_stiffelastic_vs_softfluidic) %>% arrange(padj) %>% drop_na(padj)
res_mut_stiffelastic_vs_softelastic <- as.data.frame(res_mut_stiffelastic_vs_softelastic) %>% arrange(padj) %>% drop_na(padj)
res_mut_softfluidic_vs_softelastic <- as.data.frame(res_mut_softfluidic_vs_softelastic) %>% arrange(padj) %>% drop_na(padj)

write.csv(res_mut_stiffelastic_vs_softfluidic, file.path(results_dir, "deseq2_mut_stiffelastic_vs_softfluidic.csv"))
write.csv(res_mut_stiffelastic_vs_softelastic, file.path(results_dir, "deseq2_mut_stiffelastic_vs_softelastic.csv"))
write.csv(res_mut_softfluidic_vs_softelastic, file.path(results_dir, "deseq2_mut_softfluidic_vs_softelastic.csv"))

## Soft vs Stiff ------------------------------------------------

meta_dta_mut$SiffSoft <- str_split(meta_dta_mut$clusterName, "-", Inf, TRUE)[, 1]
meta_dta_mut$SiffSoft <- factor(meta_dta_mut$SiffSoft)
dds <- DESeqDataSetFromMatrix(
  countData = total_rna_mut,
  colData = meta_dta_mut,
  design = ~ 0 + Patient + SiffSoft
)
dds <- dds[keep, ]
dds <- estimateSizeFactors(dds)
dds <- DESeq(dds)
vsd <- vst(dds)

res_mut_stiffelastic_vs_softfluidic_collapsed <- results(dds, name = "SiffSoftStiff")
res_mut_stiffelastic_vs_softfluidic_collapsed$symbol <- gene_symbols
res_mut_stiffelastic_vs_softfluidic_collapsed <- as.data.frame(res_mut_stiffelastic_vs_softfluidic_collapsed) %>% arrange(padj) %>% drop_na(padj)

write.csv(res_mut_stiffelastic_vs_softfluidic_collapsed, file.path(results_dir, "deseq2_mut_stiffelastic_vs_softfluidic_collapsed.csv"))

## 1 vs all ------------------------------------------------------------

groups <- c("Stiff_Elastic", "Soft_Elastic", "Soft_Fluidic")

mut_each_vs_all_list <- list()
for (grp in groups) {
  message("Running DESeq2 for: ", grp)

  dds <- DESeqDataSetFromMatrix(
    countData = total_rna_mut,
    colData = meta_dta_mut,
    design = as.formula(paste("~ 0 + Patient +", grp))
  )

  dds <- dds[keep, ]
  dds <- estimateSizeFactors(dds)
  dds <- DESeq(dds)
  vsd <- vst(dds)

  res <- results(dds, name = paste0(grp, "1"))
  res$symbol <- gene_symbols
  res_df <- as.data.frame(res) %>%
    arrange(padj) %>%
    drop_na(padj)

  outfn <- file.path(results_dir, paste0("deseq2_mut_", group_filename_labels[[grp]], "_vs_all.csv"))
  mut_each_vs_all_list[[grp]] <- res_df
  write.csv(res_df, outfn, row.names = TRUE)
}

# Interaction model -----------------------------------

anno_rna_dta$Tumortype <- factor(anno_rna_dta$Tumortype, levels = c("IDH_glioma", "GBM"))

dds <- DESeqDataSetFromMatrix(
  countData = total_rna,
  colData = anno_rna_dta,
  design = ~ clusterName + Tumortype + clusterName:Tumortype
)
dds <- dds[keep, ]
dds <- estimateSizeFactors(dds)
dds <- DESeq(dds)

res_int_softfluidic <- results(dds, name = "clusterNameSoft.Fluidic.TumortypeGBM")
res_int_stiffelastic <- results(dds, name = "clusterNameStiff.Elastic.TumortypeGBM")

res_int_softfluidic$symbol <- gene_symbols
res_int_stiffelastic$symbol <- gene_symbols

res_int_softfluidic <- as.data.frame(res_int_softfluidic) %>% arrange(padj)
res_int_stiffelastic <- as.data.frame(res_int_stiffelastic) %>% arrange(padj)

write.csv(res_int_softfluidic, file.path(results_dir, "deseq2_int_softfluidic_vs_softelastic.csv"))
write.csv(res_int_stiffelastic, file.path(results_dir, "deseq2_int_stiffelastic_vs_softelastic.csv"))

# Model comparison -----------------------------------

names(wt_each_vs_all_list) <- c("Wt_StE_vs_All", "Wt_SoE_vs_All", "Wt_SoF_vs_All")
names(mut_each_vs_all_list) <- c("Mut_StE_vs_All", "Mut_SoE_vs_All", "Mut_SoF_vs_All")

list(
  "Wt_StE_vs_SoF" = res_wt_stiffelastic_vs_softfluidic,
  "Wt_StE_vs_SoE" = res_wt_stiffelastic_vs_softelastic,
  "Wt_SoF_vs_SoE" = res_wt_softfluidic_vs_softelastic,
  "Mut_StE_vs_SoF" = res_mut_stiffelastic_vs_softfluidic,
  "Mut_StE_vs_SoE" = res_mut_stiffelastic_vs_softelastic,
  "Mut_SoF_vs_SoE" = res_mut_softfluidic_vs_softelastic
) -> pairwise_list

c(wt_each_vs_all_list, mut_each_vs_all_list, pairwise_list) -> all_contrasts_list

lapply(all_contrasts_list, function(x) {
  x <- x[!is.na(x$padj), ]
  all_de <- x[x$padj < 0.05, ]
  up_de <- all_de[all_de$log2FoldChange > 0, ]
  down_de <- all_de[all_de$log2FoldChange < 0, ]
  c(nrow(all_de), nrow(up_de), nrow(down_de))
}) -> de_summary

de_summary_df <- as.data.frame(do.call(rbind, de_summary))
colnames(de_summary_df) <- c("all_DE", "up_DE", "down_DE")
de_summary_df$contrast <- factor(names(all_contrasts_list))
de_summary_df <- de_summary_df %>% relocate(contrast)

de_summary_df$IDH.status <- str_split(de_summary_df$contrast, "_", Inf, TRUE)[, 1]
de_summary_df$Group1 <- str_split(de_summary_df$contrast, "_", Inf, TRUE)[, 2]
de_summary_df$Group2 <- str_split(de_summary_df$contrast, "_", Inf, TRUE)[, 4]

df_plot <- de_summary_df %>%
  pivot_longer(
    cols = c(up_DE, down_DE),
    names_to = "Direction",
    values_to = "n"
  ) %>%
  mutate(
    Direction = recode(Direction, "up_DE" = "Up-regulated", "down_DE" = "Down-regulated"),
    Direction = factor(Direction, levels = c("Down-regulated", "Up-regulated"))
  )

df_plot$contrast <- apply(str_split(df_plot$contrast, "_", Inf, TRUE)[, 2:4], 1, paste0, collapse = "_")
df_plot$IDH.status <- factor(df_plot$IDH.status, levels = c("Mut", "Wt"), labels = c("IDH-Mut", "IDH-WT"))

p <- ggplot(df_plot, aes(x = n, y = contrast, fill = Direction)) +
  geom_col(width = 0.75, color = "black") +
  facet_wrap(~IDH.status, nrow = 1) +
  scale_fill_manual(values = c("Down-regulated" = "grey50", "Up-regulated" = "black")) +
  labs(y = NULL, x = "Number of DE genes") +
  scale_y_discrete(labels = function(x) gsub("VS ", "", gsub(" • ", "\n", x))) +
  theme_paper(12) +
  theme(legend.position = "bottom")

write.csv(df_plot, file.path(results_dir, "DE_genes_numbers.csv"), row.names = FALSE)
ggsave(file.path(figures_dir, "DE_genes_numbers.pdf"), plot = p, width = 5, height = 3, dpi = 700)
