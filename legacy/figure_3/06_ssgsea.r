library(GSVA)
library(DESeq2)
library(org.Hs.eg.db)
library(tidyverse)
library(cowplot)

source("utils.R")
source("utils/MEM_cluster_comparisons.R")

# Paths and constants ---------------------------------------
output_dir <- "Figure_3/figures/ssgsea"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

cluster_levels_full <- c("Soft-Elastic", "Soft-Fluidic", "Stiff-Elastic")

# Helpers ---------------------------------------
map_gene_sets_to_entrez <- function(gene_sets_symbol) {
  gene_sets_entrez <- lapply(gene_sets_symbol, function(genes) {
    AnnotationDbi::mapIds(
      x = org.Hs.eg.db,
      keys = genes,
      column = "ENTREZID",
      keytype = "SYMBOL",
      multiVals = "first"
    ) %>%
      unname() %>%
      as.character() %>%
      na.omit() %>%
      unique()
  })

  gene_sets_entrez[lengths(gene_sets_entrez) > 0]
}

score_ssgsea <- function(norm_mat, sample_meta, gene_sets_symbol) {
  gene_sets_entrez <- map_gene_sets_to_entrez(gene_sets_symbol)
  if (length(gene_sets_entrez) == 0) {
    stop("No genes mapped to Entrez IDs for the provided gene sets.")
  }

  ssgsea_scores <- gsva(ssgseaParam(norm_mat, gene_sets_entrez))
  ssgsea_scores <- t(scale(t(ssgsea_scores)))

  as.data.frame(t(ssgsea_scores)) %>%
    rownames_to_column("SampleID") %>%
    left_join(sample_meta, by = "SampleID") %>%
    drop_na(cluster_name) %>%
    pivot_longer(
      cols = -c(SampleID, cluster_name, Patient.Code, IDH.status),
      names_to = "name",
      values_to = "value"
    )
}

# Input data ---------------------------------------
dds <- readRDS("Figure_3/results/dds.rds")
dds$Tumortype <- factor(
  dds$Tumortype,
  levels = c("GBM", "IDH_glioma"),
  labels = c("IDHwt", "IDHmut")
)

norm_mat <- assay(vst(dds))
sample_meta <- tibble(
  SampleID = colnames(norm_mat),
  Patient.Code = dds$Patient,
  IDH.status = dds$Tumortype,
  cluster_name = dds$clusterName
)

# Cell type signatures ---------------------------------------
atlas_genesets <- readRDS("Figure_3/data/VascularAtlas_GeneSets.rds")
gene_names <- unname(unlist(atlas_genesets))
dup_gene_names <- gene_names[duplicated(gene_names)]
atlas_genesets_unique <- lapply(atlas_genesets, function(x) x[!x %in% dup_gene_names])
atlas_genesets_unique[["Fibro"]]  <- c(atlas_genesets_unique[["Perivascular Fibroblast"]], atlas_genesets_unique[["Meningeal Fibroblast"]])

scores_celltype <- score_ssgsea(norm_mat, sample_meta, atlas_genesets_unique)
scores_celltype$name <- factor(scores_celltype$name)
levels(scores_celltype$name) <- c(
  "Astro",
  "BEC-A",
  "BEC-C",
  "BEC-V",
  "Epend",
  "Fibro",
  "Myeloid",
  "MF",
  "Neuron",
  "Oligo",
  "OPC",
  "Peri",
  "PVF",
  "SMC",
  "Tcell"
)

scores_celltype <- scores_celltype %>% filter(name != "Fibro")
scores_celltype_tmp <- scores_celltype
scores_celltype_tmp$IDH.status <- factor(scores_celltype_tmp$IDH.status, levels = c("IDHmut", "IDHwt"))
results_celltype <- analyze_3_cluster_comparisons(
  data = scores_celltype_tmp,
  cluster_colors = palette_mre_profile,
  cluster_levels = cluster_levels_full,
  adjust_method = "tukey",
  #plot_ncol = 2,
  #facet_ncol = 7,
  show_ns = FALSE,
  verbose = TRUE
)

scores_celltype_stiff_soft <- scores_celltype %>%
  mutate(cluster_name = str_split_fixed(cluster_name, "-", 2)[, 1])
scores_celltype_stiff_soft$cluster_name[scores_celltype_stiff_soft$cluster_name=="Stiff"] <- "Stiff-Elastic"
scores_celltype_stiff_soft$cluster_name[scores_celltype_stiff_soft$cluster_name=="Soft"] <- "Other"

results_celltype_stiff_soft <- analyze_2_cluster_comparisons(
  data = scores_celltype_stiff_soft,
  cluster_colors = setNames(c("grey50", "#B22222"), c("Other", "Stiff-Elastic")),
  cluster_levels = c("Other", "Stiff-Elastic"),
  plot_ncol = 2,
  adjust_method = "tukey",
  facet_ncol = 7,
  show_ns = FALSE,
  verbose = TRUE
)

scores_celltype_elastic_fluidic <- scores_celltype %>%
  mutate(cluster_name = str_split_fixed(cluster_name, "-", 2)[, 2])

results_celltype_elastic_fluidic <- analyze_2_cluster_comparisons(
  data = scores_celltype_elastic_fluidic,
  cluster_colors = palette_elastic_fluidic,
  cluster_levels = c("Elastic", "Fluidic"),
  adjust_method = "tukey",
  plot_ncol = 2,
  facet_ncol = 7,
  show_ns = FALSE,
  verbose = TRUE
)

write.csv(scores_celltype, file.path("Figure_3/results", "celltype_ssgsea_scores.csv"), row.names = FALSE)

# Matrisome gene sets ---------------------------------------
gmt_files <- list.files("Figure_3/data/matrisome_gene_sets", pattern = "\\.gmt$", full.names = TRUE)
gene_sets_matrisome <- lapply(gmt_files, function(x) fgsea::gmtPathways(x)[[1]])
names(gene_sets_matrisome) <- tools::file_path_sans_ext(basename(gmt_files))

scores_matrisome <- score_ssgsea(norm_mat, sample_meta, gene_sets_matrisome) %>%
  mutate(name = factor(name))

results_matrisome <- analyze_3_cluster_comparisons(
  data = scores_matrisome,
  cluster_colors = palette_mre_profile,
  cluster_levels = cluster_levels_full,
  adjust_method = "tukey",
  plot_ncol = 2,
  facet_ncol = 3,
  show_ns = FALSE,
  verbose = TRUE
)

scores_matrisome_stiff_soft <- scores_matrisome %>%
  mutate(cluster_name = str_split_fixed(cluster_name, "-", 2)[, 1])

results_matrisome_stiff_soft <- analyze_2_cluster_comparisons(
  data = scores_matrisome_stiff_soft,
  cluster_colors = palette_stiff_soft,
  cluster_levels = c("Soft", "Stiff"),
  adjust_method = "tukey",
  plot_ncol = 2,
  facet_ncol = 3,
  show_ns = FALSE,
  verbose = TRUE
)

scores_matrisome_elastic_fluidic <- scores_matrisome %>%
  mutate(cluster_name = str_split_fixed(cluster_name, "-", 2)[, 2])

results_matrisome_elastic_fluidic <- analyze_2_cluster_comparisons(
  data = scores_matrisome_elastic_fluidic,
  cluster_colors = palette_elastic_fluidic,
  cluster_levels = c("Elastic", "Fluidic"),
  adjust_method = "tukey",
  plot_ncol = 2,
  facet_ncol = 3,
  show_ns = FALSE,
  verbose = TRUE
)

# ECM gene sets ---------------------------------------
ecm_signatures <- read.csv("Figure_3/data/ecm_signatures.csv") %>%
  filter(!is.na(Gene), Gene != "") %>%
  dplyr::select(Gene, Signature)

ecm_gene_sets <- list(
  ECMhi = ecm_signatures %>% filter(Signature == "ECMhi") %>% pull(Gene),
  ECMlo = ecm_signatures %>% filter(Signature == "ECMlo") %>% pull(Gene)
)

scores_ecm <- score_ssgsea(norm_mat, sample_meta, ecm_gene_sets)

results_ecm <- analyze_3_cluster_comparisons(
  data = scores_ecm,
  cluster_colors = palette_mre_profile,
  cluster_levels = cluster_levels_full,
  adjust_method = "tukey",
  plot_ncol = 2,
  facet_ncol = 3,
  show_ns = FALSE,
  verbose = TRUE
)

scores_ecm_stiff_soft <- scores_ecm %>%
  mutate(cluster_name = str_split_fixed(cluster_name, "-", 2)[, 1])

results_ecm_stiff_soft <- analyze_2_cluster_comparisons(
  data = scores_ecm_stiff_soft,
  cluster_colors = palette_stiff_soft,
  cluster_levels = c("Soft", "Stiff"),
  adjust_method = "tukey",
  plot_ncol = 2,
  facet_ncol = 3,
  show_ns = FALSE,
  verbose = TRUE
)

scores_ecm_elastic_fluidic <- scores_ecm %>%
  mutate(cluster_name = str_split_fixed(cluster_name, "-", 2)[, 2])

results_ecm_elastic_fluidic <- analyze_2_cluster_comparisons(
  data = scores_ecm_elastic_fluidic,
  cluster_colors = palette_elastic_fluidic,
  cluster_levels = c("Elastic", "Fluidic"),
  plot_ncol = 2,
  adjust_method = "tukey",
  facet_ncol = 3,
  show_ns = FALSE,
  verbose = TRUE
)

# P-FB signature ---------------------------------------
pfb_signature_genes <- readLines("Figure_3/data/P-FB_signature_genes.txt") %>%
  trimws() %>%
  .[. != ""] %>%
  unique()

pfb_gene_sets <- list(P_FB = pfb_signature_genes)

scores_pfb <- score_ssgsea(norm_mat, sample_meta, pfb_gene_sets) %>%
  mutate(name = factor(name, levels = "P_FB", labels = "P-FB"))

results_pfb <- analyze_3_cluster_comparisons(
  data = scores_pfb,
  cluster_colors = palette_mre_profile,
  cluster_levels = cluster_levels_full,
  adjust_method = "tukey",
  plot_ncol = 1,
  facet_ncol = 1,
  show_ns = FALSE,
  verbose = TRUE
)

scores_pfb_stiff_soft <- scores_pfb %>%
  mutate(cluster_name = str_split_fixed(cluster_name, "-", 2)[, 1])

results_pfb_stiff_soft <- analyze_2_cluster_comparisons(
  data = scores_pfb_stiff_soft,
  cluster_colors = palette_stiff_soft,
  cluster_levels = c("Soft", "Stiff"),
  adjust_method = "tukey",
  plot_ncol = 1,
  facet_ncol = 1,
  show_ns = FALSE,
  verbose = TRUE
)

scores_pfb_elastic_fluidic <- scores_pfb %>%
  mutate(cluster_name = str_split_fixed(cluster_name, "-", 2)[, 2])

results_pfb_elastic_fluidic <- analyze_2_cluster_comparisons(
  data = scores_pfb_elastic_fluidic,
  cluster_colors = palette_elastic_fluidic,
  cluster_levels = c("Elastic", "Fluidic"),
  plot_ncol = 1,
  adjust_method = "tukey",
  facet_ncol = 1,
  show_ns = FALSE,
  verbose = TRUE
)

# Nomura 2025 ---------------------------------------
nomura_sig <- read.csv("Figure_3/data/Nomura_2025_signatures.csv", check.names = FALSE)
nomura_sig_l <- lapply(nomura_sig, function(genes) {
  genes[!is.na(genes) & genes != ""]
})
nomura_sig_l <- nomura_sig_l[grepl("^MP", names(nomura_sig_l))]
nomura_sig_l <- nomura_sig_l[
  order(as.numeric(str_split_fixed(names(nomura_sig_l), "_", 3)[, 2]))
]

nomura_sig_l[["MP_1015_Stress"]] <- c(
  nomura_sig_l[["MP_10_Stress1"]],
  nomura_sig_l[["MP_15_Stress2"]]
)

nomura_sig_l[["MP_914_NEU_like"]] <- c(
  nomura_sig_l[["MP_9_ExN"]],
  nomura_sig_l[["MP_14_NRGN"]]
)

nomura_sig_l[["MP_10_Stress1"]] <- NULL
nomura_sig_l[["MP_15_Stress2"]] <- NULL
nomura_sig_l[["MP_9_ExN"]] <- NULL
nomura_sig_l[["MP_14_NRGN"]] <- NULL

names(nomura_sig_l) <- str_split_fixed(names(nomura_sig_l), "_", 3)[, 3]



scores_nomura <- score_ssgsea(norm_mat, sample_meta, nomura_sig_l) %>%
  mutate(name = factor(name, levels = names(nomura_sig_l)))

results_nomura <- analyze_3_cluster_comparisons(
  data = scores_nomura,
  cluster_colors = palette_mre_profile,
  cluster_levels = cluster_levels_full,
  plot_ncol = 4,
  facet_ncol = 3,
  show_ns = FALSE,
  verbose = TRUE
)

scores_nomura_stiff_soft <- scores_nomura %>%
  mutate(cluster_name = str_split_fixed(cluster_name, "-", 2)[, 1])

results_nomura_stiff_soft <- analyze_2_cluster_comparisons(
  data = scores_nomura_stiff_soft,
  cluster_colors = palette_stiff_soft,
  cluster_levels = c("Soft", "Stiff"),
  adjust_method = "tukey",
  plot_ncol = 4,
  facet_ncol = 3,
  show_ns = FALSE,
  verbose = TRUE
)

scores_nomura_elastic_fluidic <- scores_nomura %>%
  mutate(cluster_name = str_split_fixed(cluster_name, "-", 2)[, 2])

results_nomura_elastic_fluidic <- analyze_2_cluster_comparisons(
  data = scores_nomura_elastic_fluidic,
  cluster_colors = palette_elastic_fluidic,
  cluster_levels = c("Elastic", "Fluidic"),
  plot_ncol = 4,
  adjust_method = "tukey",
  facet_ncol = 3,
  show_ns = FALSE,
  verbose = TRUE
)

# Wang subtypes ---------------------------------------
wang_subtypes <- read.csv("Figure_3/data/wang_subtypes.csv") %>%
  filter(!is.na(Subtype), !is.na(Gene), Gene != "")
wang_subtypes_l <- split(wang_subtypes$Gene, wang_subtypes$Subtype)

scores_wang <- score_ssgsea(norm_mat, sample_meta, wang_subtypes_l)

scores_wang$IDH.status <- factor(scores_wang$IDH.status, levels = c("IDHmut", "IDHwt"))

results_wang <- analyze_3_cluster_comparisons(
  data = scores_wang,
  cluster_colors = palette_mre_profile,
  cluster_levels = cluster_levels_full,
  plot_ncol = 2,
  adjust_method = "tukey",
  facet_ncol = 3,
  show_ns = FALSE,
  verbose = TRUE
)

scores_wang_stiff_soft <- scores_wang %>%
  mutate(cluster_name = str_split_fixed(cluster_name, "-", 2)[, 1])

results_wang_stiff_soft <- analyze_2_cluster_comparisons(
  data = scores_wang_stiff_soft,
  cluster_colors = palette_stiff_soft,
  cluster_levels = c("Soft", "Stiff"),
  adjust_method = "tukey",
  plot_ncol = 2,
  facet_ncol = 3,
  show_ns = FALSE,
  verbose = TRUE
)

scores_wang_elastic_fluidic <- scores_wang %>%
  mutate(cluster_name = str_split_fixed(cluster_name, "-", 2)[, 2])

results_wang_elastic_fluidic <- analyze_2_cluster_comparisons(
  data = scores_wang_elastic_fluidic,
  cluster_colors = palette_elastic_fluidic,
  cluster_levels = c("Elastic", "Fluidic"),
  adjust_method = "tukey",
  plot_ncol = 2,
  facet_ncol = 3,
  show_ns = FALSE,
  verbose = TRUE
)

# Garofano signatures ---------------------------------------
garofano_sig <- read.csv(
  "Figure_3/data/Garofano_signatures.csv",
  check.names = FALSE,
  fileEncoding = "UTF-8-BOM"
)
garofano_sig_l <- lapply(garofano_sig, function(genes) {
  genes[!is.na(genes) & genes != ""]
})
garofano_sig_l <- garofano_sig_l[c("GPM", "MTC", "NEU", "PPR")]

scores_garofano <- score_ssgsea(norm_mat, sample_meta, garofano_sig_l) %>%
  mutate(name = factor(name, levels = names(garofano_sig_l)))

results_garofano <- analyze_3_cluster_comparisons(
  data = scores_garofano,
  cluster_colors = palette_mre_profile,
  cluster_levels = cluster_levels_full,
  adjust_method = "tukey",
  plot_ncol = 2,
  facet_ncol = 2,
  show_ns = FALSE,
  verbose = TRUE
)

scores_garofano_stiff_soft <- scores_garofano %>%
  mutate(cluster_name = str_split_fixed(cluster_name, "-", 2)[, 1])

results_garofano_stiff_soft <- analyze_2_cluster_comparisons(
  data = scores_garofano_stiff_soft,
  cluster_colors = palette_stiff_soft,
  cluster_levels = c("Soft", "Stiff"),
  adjust_method = "tukey",
  plot_ncol = 2,
  facet_ncol = 2,
  show_ns = FALSE,
  verbose = TRUE
)

scores_garofano_elastic_fluidic <- scores_garofano %>%
  mutate(cluster_name = str_split_fixed(cluster_name, "-", 2)[, 2])

results_garofano_elastic_fluidic <- analyze_2_cluster_comparisons(
  data = scores_garofano_elastic_fluidic,
  cluster_colors = palette_elastic_fluidic,
  cluster_levels = c("Elastic", "Fluidic"),
  plot_ncol = 2,
  facet_ncol = 2,
  show_ns = FALSE,
  verbose = TRUE
)

# Combined analysis handle for interactive use
results <- list(
  celltype = results_celltype,
  celltype_stiff_soft = results_celltype_stiff_soft,
  celltype_elastic_fluidic = results_celltype_elastic_fluidic,
  matrisome = results_matrisome,
  matrisome_stiff_soft = results_matrisome_stiff_soft,
  matrisome_elastic_fluidic = results_matrisome_elastic_fluidic,
  ecm = results_ecm,
  ecm_stiff_soft = results_ecm_stiff_soft,
  ecm_elastic_fluidic = results_ecm_elastic_fluidic,
  pfb = results_pfb,
  pfb_stiff_soft = results_pfb_stiff_soft,
  pfb_elastic_fluidic = results_pfb_elastic_fluidic,
  nomura = results_nomura,
  nomura_stiff_soft = results_nomura_stiff_soft,
  nomura_elastic_fluidic = results_nomura_elastic_fluidic,
  wang = results_wang,
  wang_stiff_soft = results_wang_stiff_soft,
  wang_elastic_fluidic = results_wang_elastic_fluidic,
  garofano = results_garofano,
  garofano_stiff_soft = results_garofano_stiff_soft,
  garofano_elastic_fluidic = results_garofano_elastic_fluidic
)

# Plot export ---------------------------------------
ggsave(
  plot = results_celltype$plot,
  path = output_dir,
  filename = "celltype_ssgsea.pdf",
  width = 16,
  height = 5,
  dpi = 700
)

ggsave(
  plot = results_celltype_stiff_soft$plot,
  path = output_dir,
  filename = "celltype_ssgsea_simplified.pdf",
  width = 16,
  height = 5,
  dpi = 700
)

ggsave(
  plot = results_celltype_elastic_fluidic$plot,
  path = output_dir,
  filename = "celltype_ssgsea_simplified_elastic_fluidic.pdf",
  width = 16,
  height = 5,
  dpi = 700
)

ggsave(
  plot = results_matrisome$plot,
  path = output_dir,
  filename = "matrisome_ssgsea.pdf",
  width = 15,
  height = 7,
  dpi = 700
)

ggsave(
  plot = results_matrisome_stiff_soft$plot,
  path = output_dir,
  filename = "matrisome_ssgsea_simplified.pdf",
  width = 15,
  height = 7,
  dpi = 700
)

ggsave(
  plot = results_matrisome_elastic_fluidic$plot,
  path = output_dir,
  filename = "matrisome_ssgsea_simplified_elastic_fluidic.pdf",
  width = 15,
  height = 7,
  dpi = 700
)

ggsave(
  plot = results_ecm$plot,
  path = output_dir,
  filename = "ecmhilo_ssgsea.pdf",
  width = 5,
  height = 4,
  dpi = 700
)

ggsave(
  plot = results_ecm_stiff_soft$plot,
  path = output_dir,
  filename = "ecmhilo_ssgsea_simplified.pdf",
  width = 5,
  height = 4,
  dpi = 700
)

ggsave(
  plot = results_ecm_elastic_fluidic$plot,
  path = output_dir,
  filename = "ecmhilo_ssgsea_simplified_elastic_fluidic.pdf",
  width = 5,
  height = 4,
  dpi = 700
)

ggsave(
  plot = results_pfb$plot,
  path = output_dir,
  filename = "pfb_ssgsea.pdf",
  width = 4,
  height = 4,
  dpi = 700
)

ggsave(
  plot = results_pfb_stiff_soft$plot,
  path = output_dir,
  filename = "pfb_ssgsea_simplified.pdf",
  width = 4,
  height = 4,
  dpi = 700
)

ggsave(
  plot = results_pfb_elastic_fluidic$plot,
  path = output_dir,
  filename = "pfb_ssgsea_simplified_elastic_fluidic.pdf",
  width = 4,
  height = 4,
  dpi = 700
)

ggsave(
  plot = results_nomura_stiff_soft$plot,
  path = output_dir,
  filename = "nomura_ssgsea_simplified.pdf",
  width = 18,
  height = 6,
  dpi = 700
)

ggsave(
  plot = results_nomura_elastic_fluidic$plot,
  path = output_dir,
  filename = "nomura_ssgsea_simplified_elastic_fluidic.pdf",
  width = 18,
  height = 6,
  dpi = 700
)

ggsave(
  plot = results_wang$plot,
  path = output_dir,
  filename = "wang_subtype_ssgsea.pdf",
  width = 3.4,
  height = 5,
  dpi = 700
)

ggsave(
  plot = results_wang_stiff_soft$plot,
  path = output_dir,
  filename = "wang_subtype_ssgsea_simplified.pdf",
  width = 7,
  height = 4,
  dpi = 700
)

ggsave(
  plot = results_wang_elastic_fluidic$plot,
  path = output_dir,
  filename = "wang_subtype_ssgsea_simplified_elastic_fluidic.pdf",
  width = 7,
  height = 4,
  dpi = 700
)

ggsave(
  plot = results_garofano$plot,
  path = output_dir,
  filename = "garofano_ssgsea.pdf",
  width = 7,
  height = 4,
  dpi = 700
)

ggsave(
  plot = results_garofano_stiff_soft$plot,
  path = output_dir,
  filename = "garofano_ssgsea_simplified.pdf",
  width = 7,
  height = 4,
  dpi = 700
)

ggsave(
  plot = results_garofano_elastic_fluidic$plot,
  path = output_dir,
  filename = "garofano_ssgsea_simplified_elastic_fluidic.pdf",
  width = 7,
  height = 4,
  dpi = 700
)
