library(DESeq2)
library(tidyverse)
library(org.Hs.eg.db)

# Preprocessing -----------------------------------

mre_clusters <- read.csv("Figure_1/results/MRE_clusters.csv", row.names = 1)
total_rna <- read.csv("Figure_3/data/totalRNA_ComBat_corrected.csv", row.names = 1)
colnames(total_rna) <- gsub("\\.", "-", colnames(total_rna))

anno_rna_dta <- read.csv("Figure_3/data/Anno_RNA_CLEAN.csv", row.names = 1)
anno_rna_dta$Sample <- rownames(anno_rna_dta)

anno_rna_dta <- anno_rna_dta %>%
  left_join(mre_clusters, by = "Sample")

total_rna <- total_rna[,!is.na(anno_rna_dta$cluster_name)]
anno_rna_dta <- anno_rna_dta[!is.na(anno_rna_dta$cluster_name),]
anno_rna_dta$cluster_name <- factor(anno_rna_dta$cluster_name, levels = c("Soft-Elastic", "Soft-Fluidic", "Stiff-Elastic"))

anno_rna_dta %>% mutate(dummy = "1", clusterName = cluster_name) %>% pivot_wider(names_from = cluster_name, values_from = dummy, values_fill = "0") -> anno_rna_dta
colnames(anno_rna_dta) <- gsub("-", "_", colnames(anno_rna_dta))

# gene-level filtering
keep <- rowSums(total_rna >= 10) >= min(table(anno_rna_dta$clusterName))

# symbol to entrez mapping
gene_symbols <- mapIds(org.Hs.eg.db,
                       keys = rownames(total_rna)[keep],
                       column = "SYMBOL",
                       keytype = "ENTREZID",
                       multiVals = "first")


# All samples -----------------------------------

dds <- DESeqDataSetFromMatrix(countData = total_rna,
                              colData = anno_rna_dta,
                              design = ~ 0 + Patient + clusterName)
dds <- dds[keep, ]
dds <- estimateSizeFactors(dds)
dds <- DESeq(dds)
saveRDS(dds, "Figure_3/results/dds.rds")


# IDH WT -----------------------------------------------------------

total_rna_wt <- total_rna[,anno_rna_dta$Tumortype == "GBM"]
meta_dta_wt <- anno_rna_dta[anno_rna_dta$Tumortype == "GBM",]

## 1 vs 1 ------------------------------------------------------------

dds <- DESeqDataSetFromMatrix(countData = total_rna_wt,
                              colData = meta_dta_wt,
                              design = ~ 0 + Patient + clusterName)
dds <- dds[keep,]
dds <- estimateSizeFactors(dds)
dds <- DESeq(dds)
vsd <- vst(dds)


res_wt_stiffelastic_vs_softfluidic <- results(dds,  contrast = c("clusterName",
                                                                 "Stiff.Elastic",
                                                                 "Soft.Fluidic"))
res_wt_stiffelastic_vs_softelastic <- results(dds,  name = "clusterNameStiff.Elastic")
res_wt_softfluidic_vs_softelastic <- results(dds,  name = "clusterNameSoft.Fluidic")

res_wt_stiffelastic_vs_softfluidic$symbol <- gene_symbols
res_wt_stiffelastic_vs_softelastic$symbol <- gene_symbols
res_wt_softfluidic_vs_softelastic$symbol <- gene_symbols

res_wt_stiffelastic_vs_softfluidic <- as.data.frame(res_wt_stiffelastic_vs_softfluidic) %>% arrange(padj) %>% drop_na(padj)
res_wt_stiffelastic_vs_softelastic <- as.data.frame(res_wt_stiffelastic_vs_softelastic) %>% arrange(padj) %>% drop_na(padj)
res_wt_softfluidic_vs_softelastic <- as.data.frame(res_wt_softfluidic_vs_softelastic) %>% arrange(padj) %>% drop_na(padj)

write.csv(res_wt_stiffelastic_vs_softfluidic, "Figure_3/results/deseq2_wt_stiffelastic_vs_softfluidic.csv")
write.csv(res_wt_stiffelastic_vs_softelastic, "Figure_3/results/deseq2_wt_stiffelastic_vs_softelastic.csv")
write.csv(res_wt_softfluidic_vs_softelastic, "Figure_3/results/deseq2_wt_softfluidic_vs_softelastic.csv")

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
    colData   = meta_dta_wt,
    design    = as.formula(paste("~ 0 + Patient +", grp))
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
  
  outfn <- file.path("Figure_3/results", paste0("deseq2_wt_", group_filename_labels[[grp]], "_vs_all.csv"))
  wt_each_vs_all_list[[grp]] <- res_df
  write.csv(res_df, outfn, row.names = TRUE)
}

# IDH MUT -----------------------------------------------------------

total_rna_mut <- total_rna[,anno_rna_dta$Tumortype == "IDH_glioma"]
meta_dta_mut <- anno_rna_dta[anno_rna_dta$Tumortype == "IDH_glioma",]

## 1 vs 1 ------------------------------------------------------------

dds <- DESeqDataSetFromMatrix(countData = total_rna_mut,
                              colData = meta_dta_mut,
                              design = ~ 0 + Patient + clusterName)
dds <- dds[keep,]
dds <- estimateSizeFactors(dds)
dds <- DESeq(dds)
vsd <- vst(dds)

res_mut_stiffelastic_vs_softfluidic <- results(dds,  contrast = c("clusterName",
                                                                  "Stiff.Elastic",
                                                                  "Soft.Fluidic"))
res_mut_stiffelastic_vs_softelastic <- results(dds,  name = "clusterNameStiff.Elastic")
res_mut_softfluidic_vs_softelastic <- results(dds,  name = "clusterNameSoft.Fluidic")

res_mut_stiffelastic_vs_softfluidic$symbol <- gene_symbols
res_mut_stiffelastic_vs_softelastic$symbol <- gene_symbols
res_mut_softfluidic_vs_softelastic$symbol <- gene_symbols

res_mut_stiffelastic_vs_softfluidic <- as.data.frame(res_mut_stiffelastic_vs_softfluidic) %>% arrange(padj) %>% drop_na(padj)
res_mut_stiffelastic_vs_softelastic <- as.data.frame(res_mut_stiffelastic_vs_softelastic) %>% arrange(padj) %>% drop_na(padj)
res_mut_softfluidic_vs_softelastic <- as.data.frame(res_mut_softfluidic_vs_softelastic) %>% arrange(padj) %>% drop_na(padj)

write.csv(res_mut_stiffelastic_vs_softfluidic, "Figure_3/results/deseq2_mut_stiffelastic_vs_softfluidic.csv")
write.csv(res_mut_stiffelastic_vs_softelastic, "Figure_3/results/deseq2_mut_stiffelastic_vs_softelastic.csv")
write.csv(res_mut_softfluidic_vs_softelastic, "Figure_3/results/deseq2_mut_softfluidic_vs_softelastic.csv")


## Soft vs Stiff ------------------------------------------------

meta_dta_mut$SiffSoft <- str_split(meta_dta_mut$clusterName, "-", Inf, T)[,1]
meta_dta_mut$SiffSoft <- factor(meta_dta_mut$SiffSoft)
dds <- DESeqDataSetFromMatrix(countData = total_rna_mut,
                              colData = meta_dta_mut,
                              design = ~ 0 + Patient + SiffSoft)
dds <- dds[keep,]
dds <- estimateSizeFactors(dds)
dds <- DESeq(dds)
vsd <- vst(dds)

res_mut_stiffelastic_vs_softfluidic_collapsed <- results(dds,  name = "SiffSoftStiff")
res_mut_stiffelastic_vs_softfluidic_collapsed$symbol <- gene_symbols
res_mut_stiffelastic_vs_softfluidic_collapsed <- as.data.frame(res_mut_stiffelastic_vs_softfluidic_collapsed) %>% arrange(padj) %>% drop_na(padj)

write.csv(res_mut_stiffelastic_vs_softfluidic_collapsed, "Figure_3/results/deseq2_mut_stiffelastic_vs_softfluidic_collapsed.csv")


## 1 vs all ------------------------------------------------------------

groups <- c("Stiff_Elastic", "Soft_Elastic", "Soft_Fluidic")

mut_each_vs_all_list <- list()
for (grp in groups) {
  message("Running DESeq2 for: ", grp)
  
  dds <- DESeqDataSetFromMatrix(
    countData = total_rna_mut,
    colData   = meta_dta_mut,
    design    = as.formula(paste("~ 0 + Patient +", grp))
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
  
  outfn <- file.path("Figure_3/results", paste0("deseq2_mut_", group_filename_labels[[grp]], "_vs_all.csv"))
  mut_each_vs_all_list[[grp]] <- res_df
  write.csv(res_df, outfn, row.names = TRUE)
}

# Interaction model -----------------------------------

## MRE Stiffness -----------------------------------

anno_rna_dta$Tumortype <- factor(anno_rna_dta$Tumortype, levels = c("IDH_glioma", "GBM"))

dds <- DESeqDataSetFromMatrix(countData = total_rna,
                              colData = anno_rna_dta,
                              design = ~ clusterName + Tumortype + clusterName:Tumortype)
dds <- dds[keep,]
dds <- estimateSizeFactors(dds)
dds <- DESeq(dds)

# resultsNames(dds)
# Intercept: expression in the baseline (Moderate.Baseline, IDHmut)
# cluster_name_Fluidic.Soft_vs_Moderate.Baseline, cluster_name_Stiff.Elastic_vs_Moderate.Baseline: Cluster effects in ref (IDHmut)
# Tumortype_GBM_vs_IDH_glioma: Tumortype effect in ref (Moderate.Baseline)
# cluster_nameFluidic.Soft.TumortypeGBM, cluster_nameStiff.Elastic.TumortypeGBM: extra LFC when going from ref (IDHmut) to GBM

res_int_softfluidic <- results(dds, name="clusterNameSoft.Fluidic.TumortypeGBM")
res_int_stiffelastic <- results(dds, name="clusterNameStiff.Elastic.TumortypeGBM")

res_int_softfluidic$symbol <- gene_symbols
res_int_stiffelastic$symbol <- gene_symbols

res_int_softfluidic <- as.data.frame(res_int_softfluidic) %>% arrange(padj)
res_int_stiffelastic <- as.data.frame(res_int_stiffelastic) %>% arrange(padj)

write.csv(res_int_softfluidic, "Figure_3/results/deseq2_int_softfluidic_vs_softelastic.csv")
write.csv(res_int_stiffelastic, "Figure_3/results/deseq2_int_stiffelastic_vs_softelastic.csv")

# Model comparison -----------------------------------

names(wt_each_vs_all_list) <- c("Wt_StE_vs_All", "Wt_SoE_vs_All", "Wt_SoF_vs_All")
names(mut_each_vs_all_list) <- c("Mut_StE_vs_All", "Mut_SoE_vs_All", "Mut_SoF_vs_All")

list("Wt_StE_vs_SoF" = res_wt_stiffelastic_vs_softfluidic,
     "Wt_StE_vs_SoE" = res_wt_stiffelastic_vs_softelastic,
     "Wt_SoF_vs_SoE" = res_wt_softfluidic_vs_softelastic,
     "Mut_StE_vs_SoF" = res_mut_stiffelastic_vs_softfluidic,
     "Mut_StE_vs_SoE" = res_mut_stiffelastic_vs_softelastic,
     "Mut_SoF_vs_SoE" = res_mut_softfluidic_vs_softelastic) -> pairwise_list

c(wt_each_vs_all_list, mut_each_vs_all_list, pairwise_list) -> all_contrasts_list

lapply(all_contrasts_list, function(x) {
  x <- x[!is.na(x$padj),]
  all_de <- x[x$padj<0.05,]
  up_de <- all_de[all_de$log2FoldChange>0,]
  down_de <- all_de[all_de$log2FoldChange<0,]
  c(nrow(all_de), nrow(up_de), nrow(down_de))
}) -> de_summary

de_summary_df <- as.data.frame(do.call(rbind, de_summary))
colnames(de_summary_df) <- c("all_DE", "up_DE", "down_DE")
de_summary_df$contrast <- factor(names(all_contrasts_list))
de_summary_df <- de_summary_df %>% relocate(contrast)

#levels(de_summary_df$contrast) <- c(
#  "Mut_SoF_vs_SoE", "Mut_StE_vs_SoE", "Mut_StE_vs_SoF",
#  "Mut_SoF_vs_All", "Mut_SoE_vs_All", 
#  "Mut_StE_vs_All", "WT_SoF_vs_SoE", "WT_StE_vs_SoE",
#  "WT_StE_vs_SoF", "WT_SoF_vs_All", 
#  "WT_SoE_vs_All", "WT_StE_vs_All"
#)

de_summary_df$IDH.status  <- str_split(de_summary_df$contrast, "_", Inf, T)[,1]
de_summary_df$Group1 <- str_split(de_summary_df$contrast, "_", Inf, T)[,2]
de_summary_df$Group2 <- str_split(de_summary_df$contrast, "_", Inf, T)[,4]

# --- 1) Tidy + structure ---
df_plot <- de_summary_df %>%
  # long format for up/down stacks
  pivot_longer(
    cols = c(up_DE, down_DE),
    names_to = "Direction",
    values_to = "n"
  ) %>%
  mutate(
    Direction = recode(Direction,
                       "up_DE"   = "Up-regulated",
                       "down_DE" = "Down-regulated"),
    Direction = factor(Direction, levels = c("Down-regulated","Up-regulated"))
  )

df_plot$contrast <- apply(str_split(df_plot$contrast, "_", Inf, T)[,2:4], 1, paste0, collapse="_")
df_plot$IDH.status <- factor(df_plot$IDH.status, levels = c("Mut", "Wt"), labels = c("IDHmut", "IDHwt"))

# --- 2) Plot ---
p <- ggplot(df_plot, aes(x = n, y = contrast, fill = Direction)) +
  geom_col(width = 0.75, color = "black") +
  facet_wrap(~ IDH.status, nrow = 1) +
  scale_fill_manual(values = c("Down-regulated" = "grey50",
                               "Up-regulated"   = "black")) +
  labs(
    y = NULL,
    x = "Number of DE genes"
  ) +
  # make grouped x labels easier to read:
  scale_y_discrete(labels = function(x) gsub("VS ", "", gsub(" • ", "\n", x))) +
  theme_paper(12) +
  theme(
    legend.position = "bottom"
  )

write.csv(df_plot, "Figure_3/results/DE_genes_numbers.csv", row.names = FALSE)
ggsave(p, path="Figure_3/figures/", filename="DE_genes_numbers.pdf", width=5, height=3, dpi=700)
