#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(GSVA)
  library(DESeq2)
  library(org.Hs.eg.db)
  library(tidyverse)
})

source("src/plotting.R")
source("src/MEM_cluster_comparisons.R")

# Paths and constants ---------------------------------------
dds_path <- "data/intermediate/figure_3/gbm_care/bayesprism_malignant_gbmcare/dds_malignant_gbmcare_wt.rds"
signature_path <- "data/raw/transcriptomics/gene_sets/Nomura_2025_signatures.csv"
results_dir <- "outputs/results/figure_3/gbm_care/bayesprism_malignant_gbmcare_ssgsea_nomura"
figure_dir <- "outputs/figures/figure_3/gbm_care/bayesprism_malignant_gbmcare_ssgsea_nomura"

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

cluster_levels_full <- c("Soft-Elastic", "Soft-Fluidic", "Stiff-Elastic")

plot_width  <- 10.2
plot_height <- 2.75

# Helpers ---------------------------------------
load_nomura_gene_sets <- function(path = signature_path) {
  nomura_sig <- read.csv(path, check.names = FALSE)

  nomura_sig_l <- lapply(nomura_sig, function(genes) {
    genes[!is.na(genes) & genes != ""]
  })

  nomura_sig_l <- nomura_sig_l[grepl("^MP", names(nomura_sig_l))]
  if (length(nomura_sig_l) == 0) {
    stop("No Nomura signatures with names starting with 'MP' were found in: ", path)
  }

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

  names(nomura_sig_l) <- sub("^MP_[0-9]+_", "", names(nomura_sig_l))
  nomura_sig_l <- lapply(nomura_sig_l, unique)

  nomura_sig_l
}

map_gene_sets_to_entrez <- function(gene_sets_symbol) {
  gene_sets_entrez <- lapply(gene_sets_symbol, function(genes) {
    genes <- unique(as.character(genes))
    genes <- genes[!is.na(genes) & genes != ""]

    if (length(genes) == 0) {
      return(character(0))
    }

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

  scores_long <- as.data.frame(t(ssgsea_scores)) %>%
    rownames_to_column("SampleID") %>%
    left_join(sample_meta, by = "SampleID") %>%
    drop_na(cluster_name) %>%
    pivot_longer(
      cols = -c(SampleID, cluster_name, Patient.Code, IDH.status),
      names_to = "name",
      values_to = "value"
    )

  list(
    score_matrix = ssgsea_scores,
    scores_long = scores_long
  )
}

save_results_bundle <- function(result_obj, prefix) {
  saveRDS(result_obj, file.path(results_dir, paste0(prefix, "_results.rds")))
  write.csv(
    result_obj$data_summarised,
    file.path(results_dir, paste0(prefix, "_summary.csv")),
    row.names = FALSE
  )
  write.csv(
    result_obj$stats_within,
    file.path(results_dir, paste0(prefix, "_stats.csv")),
    row.names = FALSE
  )
}

# Input data ---------------------------------------
dds <- readRDS(dds_path)
norm_mat <- assay(vst(dds))

sample_meta <- tibble(
  SampleID = colnames(norm_mat),
  Patient.Code = as.character(dds$Patient),
  IDH.status = as.character(dds$Tumortype),
  cluster_name = as.character(dds$clusterName)
)

sample_meta$cluster_name <- factor(sample_meta$cluster_name, levels = cluster_levels_full)

# Nomura 2025 ---------------------------------------
nomura_sig_l <- load_nomura_gene_sets()

nomura_ssgsea <- score_ssgsea(norm_mat, sample_meta, nomura_sig_l)

score_matrix_df <- as.data.frame(t(nomura_ssgsea$score_matrix)) %>%
  rownames_to_column("SampleID") %>%
  left_join(sample_meta, by = "SampleID")

write.csv(
  score_matrix_df,
  file.path(results_dir, "nomura_ssgsea_scores_wide.csv"),
  row.names = FALSE
)

scores_nomura <- nomura_ssgsea$scores_long %>%
  mutate(name = factor(name, levels = names(nomura_sig_l)))

write.csv(
  scores_nomura,
  file.path(results_dir, "nomura_ssgsea_scores_long.csv"),
  row.names = FALSE
)

# remove low-quality signatures
scores_nomura  <- scores_nomura %>% filter(!(name %in% c("RP", "MIC", "LQ")))

results_nomura <- analyze_cluster_comparisons_no_int(
  data = scores_nomura,
  cluster_colors = palette_mre_profile,
  cluster_levels = cluster_levels_full,
  #plot_ncol = 4,
  facet_ncol = 13,
  adjust_method = "tukey",
  show_ns = FALSE,
  verbose = TRUE
)

scores_nomura_stiff_soft <- scores_nomura %>%
  mutate(cluster_name = str_split_fixed(cluster_name, "-", 2)[, 1])

results_nomura_stiff_soft <- analyze_cluster_comparisons_no_int(
  data = scores_nomura_stiff_soft,
  cluster_colors = palette_stiff_soft,
  cluster_levels = c("Soft", "Stiff"),
  #plot_ncol = 4,
  facet_ncol = 13,
  adjust_method = "tukey",
  show_ns = FALSE,
  verbose = TRUE
)

scores_nomura_elastic_fluidic <- scores_nomura %>%
  mutate(cluster_name = str_split_fixed(cluster_name, "-", 2)[, 2])

results_nomura_elastic_fluidic <- analyze_cluster_comparisons_no_int(
  data = scores_nomura_elastic_fluidic,
  cluster_colors = palette_elastic_fluidic,
  cluster_levels = c("Elastic", "Fluidic"),
  #plot_ncol = 4,
  facet_ncol = 13,
  adjust_method = "tukey",
  show_ns = FALSE,
  verbose = TRUE
)

results <- list(
  nomura = results_nomura,
  nomura_stiff_soft = results_nomura_stiff_soft,
  nomura_elastic_fluidic = results_nomura_elastic_fluidic
)

saveRDS(results, file.path(results_dir, "nomura_ssgsea_results_bundle.rds"))
save_results_bundle(results_nomura, "nomura_ssgsea")
save_results_bundle(results_nomura_stiff_soft, "nomura_ssgsea_stiff_soft")
save_results_bundle(results_nomura_elastic_fluidic, "nomura_ssgsea_elastic_fluidic")

# Plot export ---------------------------------------
ggsave(
  plot = results_nomura$plot,
  path = figure_dir,
  filename = "nomura_ssgsea.pdf",
  width = plot_width,
  height = plot_height,
  dpi = 700
)

ggsave(
  plot = results_nomura_stiff_soft$plot,
  path = figure_dir,
  filename = "nomura_ssgsea_simplified.pdf",
  width = plot_width,
  height = plot_height,
  dpi = 700
)

ggsave(
  plot = results_nomura_elastic_fluidic$plot,
  path = figure_dir,
  filename = "nomura_ssgsea_simplified_elastic_fluidic.pdf",
  width = plot_width,
  height = plot_height,
  dpi = 700
)
