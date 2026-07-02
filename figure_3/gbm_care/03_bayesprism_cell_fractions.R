library(BayesPrism)
library(DESeq2)
library(edgeR)
library(tidyverse)

source("src/plotting.R")
source("src/MEM_cluster_comparisons.R")


# Load BayesPrism deconvolved expression data
bp.res <- readRDS("data/intermediate/figure_3/gbm_care/BayesPrism_res_GBM-CARE_reannotated.rds")
X <- get.exp(bp=bp.res, state.or.type="type")
fractions_res <- BayesPrism::get.fraction(bp=bp.res, which.theta = "final", state.or.type = "type")

sample_id_map <- c(
  "T19-027" = "A",
  "T19-030" = "B",
  "T19-031" = "O",
  "T19-039" = "C",
  "T20-058" = "F",
  "T20-066" = "P",
  "T20-222" = "H",
  "T20-236" = "I",
  "T20-248" = "K"
)
sample_patients <- sub("-[^-]+$", "", rownames(fractions_res))
sample_rois <- sub("^.*-", "", rownames(fractions_res))
mapped_samples <- ifelse(
  sample_patients %in% names(sample_id_map),
  paste(sample_id_map[sample_patients], sample_rois, sep = "-"),
  rownames(fractions_res)
)
rownames(fractions_res) <- mapped_samples

#write.csv(fractions_res, "outputs/results/figure_3/gbm_care/BayesPrism_fractions.csv", row.names = TRUE, quote = FALSE)


# Prepare annotation
mre_clusters <- read.csv("outputs/results/figure_2/MRE_clusters.csv", row.names = 1)
anno_rna_dta <- read.csv("data/raw/transcriptomics/Anno_RNA_CLEAN_minimal.csv", row.names = 1)
anno_rna_dta$Sample <- rownames(anno_rna_dta)

anno_rna_dta <- anno_rna_dta %>%
  left_join(mre_clusters, by = "Sample") %>%
  mutate(
    IDH.status = case_when(
      Tumortype == "GBM" ~ "IDHwt",
      Tumortype == "IDH_glioma" ~ "IDHmut",
      TRUE ~ Tumortype
    )
  )

rownames(anno_rna_dta) <- anno_rna_dta$Sample
anno_rna_dta <- anno_rna_dta[rownames(fractions_res),]

stopifnot(rownames(anno_rna_dta) == rownames(fractions_res))

fractions_res <- fractions_res[!is.na(anno_rna_dta$cluster_name),]
anno_rna_dta <- anno_rna_dta[!is.na(anno_rna_dta$cluster_name),]

anno_rna_dta$cluster_name <- factor(anno_rna_dta$cluster_name, levels = c("Soft-Elastic", "Soft-Fluidic", "Stiff-Elastic"))

colnames(anno_rna_dta) <- gsub("-", "_", colnames(anno_rna_dta))
anno_rna_dta <- as.data.frame(anno_rna_dta)
rownames(anno_rna_dta) <- anno_rna_dta$Sample


fractions_res_long <- fractions_res %>%
    as.data.frame() %>%
    rownames_to_column("Sample") %>%
    pivot_longer(!Sample, names_to = "name", values_to = "value") %>%
    left_join(anno_rna_dta, by = "Sample") %>%
    select(Patient.Code = Patient, IDH.status, cluster_name, name, value)


# Plots ---------------------------------------

# remove rare cell types
#cell_type_blacklist <- c("Cycling", "Other Stromal", "SMC", "Other_Immune")
#fractions_res_long <- fractions_res_long %>% filter(!name %in% cell_type_blacklist)
fractions_res_long$name <- factor(fractions_res_long$name)
levels(fractions_res_long$name) <- c("Astro", "BEC", "exN", "inN", "Lymphocyte", "Malignant", "Oligo", "OPC", "Other", "Pericyte", "TAM", "VLMC", "vSMC")

dummy_df <- fractions_res_long
dummy_df$IDH.status <- "IDHmut"

fractions_res_long <- bind_rows(fractions_res_long, dummy_df)

d <- fractions_res_long
results <- analyze_3_cluster_comparisons_barplot(
  data = d,
  cluster_colors = palette_mre_profile,
  cluster_levels = c("Soft-Elastic", "Soft-Fluidic", "Stiff-Elastic"),
  plot_ncol = 2,
  adjust_method = "tukey",
  show_ns = FALSE,
  y_scale = "free_y",
  verbose = TRUE
)

output_dir <- "outputs/figures/figure_3/gbm_care/deconv"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(
  plot = results$plot,
  path = output_dir,
  filename = "bayesprism_gbmcare_mem_barplot_reannotated.pdf",
  width = 12.5,
  height = 5,
  dpi = 700
)



# remove rare cell types
#cell_type_blacklist <- c("Cycling", "Other Stromal", "SMC", "Other_Immune")
#fractions_res_long <- fractions_res_long %>% filter(!name %in% cell_type_blacklist)
cell_type_blacklist <- c("exN", "inN")
d_sub  <- d %>% filter(!name %in% cell_type_blacklist)
d_sub$name <- factor(d_sub$name)

results <- analyze_3_cluster_comparisons_barplot(
  data = d_sub,
  cluster_colors = palette_mre_profile,
  cluster_levels = c("Soft-Elastic", "Soft-Fluidic", "Stiff-Elastic"),
  plot_ncol = 2,
  adjust_method = "tukey",
  show_ns = FALSE,
  y_scale = "free_y",
  verbose = TRUE
)

output_dir <- "outputs/figures/figure_3/gbm_care/deconv"
ggsave(
  plot = results$plot,
  path = output_dir,
  filename = "bayesprism_gbmcare_mem_barplot_reannotated_blacklisted.pdf",
  width = 12.5,
  height = 5,
  dpi = 700
)
