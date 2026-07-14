library(BayesPrism)
library(DESeq2)
library(edgeR)
library(tidyverse)

source("src/plotting.R")
source("src/MEM_cluster_comparisons.R")


# Load BayesPrism deconvolved expression data
bp.res <- readRDS("data/intermediate/figure_3/gbm_care/IDH-Mut/BayesPrism_res_GBM-CARE_reannotated.rds")
fractions_type <- BayesPrism::get.fraction(bp=bp.res, which.theta = "final", state.or.type = "type")
fractions_state <- BayesPrism::get.fraction(bp=bp.res, which.theta = "first", state.or.type = "state")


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
anno_rna_dta <- anno_rna_dta[rownames(fractions_type),]

stopifnot(rownames(anno_rna_dta) == rownames(fractions_type))

fractions_type <- fractions_type[!is.na(anno_rna_dta$cluster_name),]
fractions_state <- fractions_state[!is.na(anno_rna_dta$cluster_name),]
anno_rna_dta <- anno_rna_dta[!is.na(anno_rna_dta$cluster_name),]

fractions_type <- fractions_type[anno_rna_dta$cluster_name != "Soft-Fluidic",]
fractions_state <- fractions_state[anno_rna_dta$cluster_name != "Soft-Fluidic",]
anno_rna_dta <- anno_rna_dta[anno_rna_dta$cluster_name != "Soft-Fluidic",]

anno_rna_dta$cluster_name <- factor(anno_rna_dta$cluster_name, levels = c("Soft-Elastic", "Stiff-Elastic"))

colnames(anno_rna_dta) <- gsub("-", "_", colnames(anno_rna_dta))
anno_rna_dta <- as.data.frame(anno_rna_dta)
rownames(anno_rna_dta) <- anno_rna_dta$Sample


fractions_type_long <- fractions_type %>%
  as.data.frame() %>%
  rownames_to_column("Sample") %>%
  pivot_longer(!Sample, names_to = "name", values_to = "value") %>%
  left_join(anno_rna_dta, by = "Sample") %>%
  select(Patient.Code = Patient, IDH.status, cluster_name, name, value) %>%
  mutate(
    name = recode(
      name,
      "Astrocyte" = "Astro",
      "Endothel" = "BEC",
      "Endothelial" = "BEC",
      "Excitatory neuron" = "exN",
      "ExcNeuron" = "exN",
      "Inhibitory neuron" = "inN",
      "InhNeuron" = "inN",
      "Lymphocyte" = "T/B cell",
      "Malignant" = "Glioma",
      "Myeloid" = "TAM",
      "Oligodendrocyte" = "OL",
      "Pericyte" = "Peri",
      "Unresolved" = "Other"
    ),
    name = factor(name, levels = c("Astro", "BEC", "inN", "exN", "T/B cell", "Glioma", "OL", "OPC", "Other", "Peri", "TAM", "VLMC", "vSMC"))
  )

dir.create("outputs/results", recursive = TRUE, showWarnings = FALSE)
write.csv(
  fractions_type_long,
  "outputs/results/bayesprism_idhmut_fractions_type_long.csv",
  row.names = FALSE
)

fractions_state_long <- fractions_state %>%
  as.data.frame() %>%
  rownames_to_column("Sample") %>%
  pivot_longer(!Sample, names_to = "name", values_to = "value") %>%
  filter(str_ends(name, "-like")) %>%
  left_join(anno_rna_dta, by = "Sample") %>%
  select(Patient.Code = Patient, IDH.status, cluster_name, name, value) %>%
  mutate(name = factor(name))

write.csv(
  fractions_state_long,
  "outputs/results/bayesprism_idhmut_fractions_state_long.csv",
  row.names = FALSE
)


# Plots ---------------------------------------

dummy_df <- fractions_type_long
dummy_df$IDH.status <- "IDHwt"

fractions_type_long <- bind_rows(fractions_type_long, dummy_df)

type_results <- analyze_3_cluster_comparisons_barplot(
  data = fractions_type_long,
  cluster_colors = palette_mre_profile,
  cluster_levels = c("Soft-Elastic", "Stiff-Elastic"),
  plot_ncol = 2,
  adjust_method = "tukey",
  show_ns = FALSE,
  y_scale = "free_y",
  use_absolute_y_padding = FALSE,
  verbose = TRUE
)

output_dir <- "outputs/figures/figure_3/gbm_care/IDH-Mut/deconv"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(
  plot = type_results$plot,
  path = output_dir,
  filename = "bayesprism_idhmut_gbmcare_mem_barplot_reannotated.pdf",
  width = 12.5,
  height = 5,
  dpi = 700
)

dummy_df <- fractions_state_long
dummy_df$IDH.status <- "IDHwt"

fractions_state_long <- bind_rows(fractions_state_long, dummy_df)

state_results <- analyze_3_cluster_comparisons_barplot(
  data = fractions_state_long,
  cluster_colors = palette_mre_profile,
  cluster_levels = c("Soft-Elastic", "Stiff-Elastic"),
  plot_ncol = 2,
  adjust_method = "tukey",
  show_ns = FALSE,
  y_scale = "free_y",
  use_absolute_y_padding = FALSE,
  verbose = TRUE
)

ggsave(
  plot = state_results$plot,
  path = output_dir,
  filename = "bayesprism_idhmut_gbmcare_malignant_states_mem_barplot_reannotated.pdf",
  width = 12.5,
  height = 5,
  dpi = 700
)
