#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(MSnbase)
  library(tidyverse)
  library(glmmTMB)
  library(org.Hs.eg.db)
  library(parallel)
})

repo_root <- getwd()
if (!dir.exists(file.path(repo_root, "src"))) {
  repo_root <- dirname(repo_root)
}

source(file.path(repo_root, "src", "plotting.R"))

input_path <- file.path(repo_root, "outputs", "results", "figure_4", "ProteomicMSnbaseImputedNorm.rds")
annotation_path <- file.path(repo_root, "data", "raw", "proteomics", "Annotation_proteomics_minimal.csv")
clusters_path <- file.path(repo_root, "outputs", "results", "figure_2", "MRE_clusters.csv")
figure_dir <- file.path(repo_root, "outputs", "figures", "figure_4")
results_dir <- file.path(repo_root, "outputs", "results", "figure_4", "glmm_DEA")
deseq_dir <- file.path(repo_root, "outputs", "results", "figure_4", "glmm_DEA_deseq2_format")

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(deseq_dir, recursive = TRUE, showWarnings = FALSE)

res_imputed_norm <- readRDS(input_path)

prot <- exprs(res_imputed_norm)
colnames(prot) <- phenoData(res_imputed_norm)$Sample

anno_prot <- read.csv(annotation_path)
rownames(anno_prot) <- anno_prot$Sample
anno_prot$Patient.code <- anno_prot$Patient

stopifnot(all(rownames(anno_prot) == colnames(prot)))

mre_clusters <- read.csv(clusters_path, row.names = 1)
anno_prot <- anno_prot %>% left_join(mre_clusters, by = "Sample")
anno_prot$Patient.code <- dplyr::coalesce(anno_prot$Patient.code.x, anno_prot$Patient.code.y)
anno_prot$Patient.code.x <- NULL
anno_prot$Patient.code.y <- NULL
rownames(anno_prot) <- anno_prot$Sample
anno_prot$cluster_name <- factor(
  anno_prot$cluster_name,
  levels = c("Soft-Fluidic", "Soft-Elastic", "Stiff-Elastic")
)
anno_prot$cluster_name_stiff_soft <- str_split(anno_prot$cluster_name, "-", Inf, TRUE)[, 1]

calc_r2_all_models <- FALSE

Sys.setenv(
  OMP_NUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS = "1",
  VECLIB_MAXIMUM_THREADS = "1",
  BLIS_NUM_THREADS = "1"
)

run_glmm_contrast <- function(prot, anno_prot, tumor_type, predictor, coef_rows, mc_cores = 9, calc_r2 = FALSE) {
  analysis_idx <- which(anno_prot$TumorType == tumor_type)
  analysis_meta <- anno_prot[analysis_idx, , drop = FALSE]
  stopifnot(predictor %in% colnames(analysis_meta))

  n_coef <- length(coef_rows)
  coef_names <- paste0("coef_", seq_len(n_coef))
  pval_names <- paste0("pval_", seq_len(n_coef))
  out_names <- c(coef_names, pval_names, "R2_conditional", "R2_marginal")

  start_time <- Sys.time()
  res <- mclapply(
    X = seq_len(nrow(prot)),
    FUN = function(i, prot, analysis_idx, analysis_meta, predictor, coef_rows, calc_r2, out_names) {
      tryCatch({
        model_df <- data.frame(
          y = as.numeric(prot[i, analysis_idx]),
          x = analysis_meta[[predictor]],
          Patient.code = analysis_meta$Patient.code
        )

        y <- glmmTMB(
          y ~ x + (1 | Patient.code),
          family = Gamma(link = "log"),
          data = model_df
        )

        coef_summary <- summary(y)$coefficients$cond
        r2_vals <- if (calc_r2) {
          r2_estimate <- suppressMessages(suppressWarnings(performance::r2(y)))
          c(r2_estimate$R2_conditional, r2_estimate$R2_marginal)
        } else {
          c(NA_real_, NA_real_)
        }

        out <- c(
          unname(coef_summary[coef_rows, 1]),
          unname(coef_summary[coef_rows, 4]),
          r2_vals[1],
          r2_vals[2]
        )
        names(out) <- out_names
        out
      }, error = function(e) {
        out <- rep(NA_real_, length(out_names))
        names(out) <- out_names
        out
      })
    },
    prot = prot,
    analysis_idx = analysis_idx,
    analysis_meta = analysis_meta,
    predictor = predictor,
    coef_rows = coef_rows,
    calc_r2 = calc_r2,
    out_names = out_names,
    mc.cores = mc_cores,
    mc.preschedule = FALSE
  )
  print(Sys.time() - start_time)
  res
}

contrast_res_to_df <- function(res, coef_index, n_coef, protein_ids) {
  coef_name <- paste0("coef_", coef_index)
  pval_name <- paste0("pval_", coef_index)

  out <- do.call(rbind, lapply(res, function(x) {
    x <- unclass(x)
    coef_val <- if (!is.null(x[[coef_name]])) x[[coef_name]] else x[[coef_index]]
    pval_val <- if (!is.null(x[[pval_name]])) x[[pval_name]] else x[[n_coef + coef_index]]

    data.frame(
      coef = coef_val,
      pval = pval_val,
      R2_conditional = ifelse(is.na(x[["R2_conditional"]]), NA, x[["R2_conditional"]]),
      R2_marginal = x[["R2_marginal"]]
    )
  }))
  rownames(out) <- protein_ids
  out
}

run_one_vs_all <- function(prot, anno_prot, tumor_type, cluster_names, calc_r2 = FALSE) {
  res <- lapply(cluster_names, function(x_name) {
    run_glmm_contrast(
      prot = prot,
      anno_prot = anno_prot,
      tumor_type = tumor_type,
      predictor = x_name,
      coef_rows = 2,
      calc_r2 = calc_r2
    )
  })

  res_df_list <- lapply(res, function(x) {
    contrast_res_to_df(
      res = x,
      coef_index = 1,
      n_coef = 1,
      protein_ids = rownames(prot)
    )
  })
  names(res_df_list) <- cluster_names
  res_df_list
}

anno_prot$cluster_name_soe_ref <- relevel(anno_prot$cluster_name, ref = "Soft-Elastic")

res <- run_glmm_contrast(
  prot = prot,
  anno_prot = anno_prot,
  tumor_type = "Glioma",
  predictor = "cluster_name_stiff_soft",
  coef_rows = 2,
  calc_r2 = calc_r2_all_models
)
StiffSoft_IDHmut_df <- contrast_res_to_df(res, coef_index = 1, n_coef = 1, protein_ids = rownames(prot))

res <- run_glmm_contrast(
  prot = prot,
  anno_prot = anno_prot,
  tumor_type = "Glioma",
  predictor = "cluster_name",
  coef_rows = c(2, 3),
  calc_r2 = calc_r2_all_models
)
SoE_vs_SoF_IDHmut_df <- contrast_res_to_df(res, coef_index = 1, n_coef = 2, protein_ids = rownames(prot))
StE_vs_SoF_IDHmut_df <- contrast_res_to_df(res, coef_index = 2, n_coef = 2, protein_ids = rownames(prot))

res <- run_glmm_contrast(
  prot = prot,
  anno_prot = anno_prot,
  tumor_type = "Glioma",
  predictor = "cluster_name_soe_ref",
  coef_rows = 3,
  calc_r2 = calc_r2_all_models
)
StE_vs_SoE_IDHmut_df <- contrast_res_to_df(res, coef_index = 1, n_coef = 1, protein_ids = rownames(prot))

write.csv(StiffSoft_IDHmut_df, file.path(results_dir, "IDHmut_Stiff_vs_Soft.csv"), row.names = TRUE)
write.csv(SoE_vs_SoF_IDHmut_df, file.path(results_dir, "IDHmut_SoE_vs_SoF.csv"), row.names = TRUE)
write.csv(StE_vs_SoF_IDHmut_df, file.path(results_dir, "IDHmut_StE_vs_SoF.csv"), row.names = TRUE)
write.csv(StE_vs_SoE_IDHmut_df, file.path(results_dir, "IDHmut_StE_vs_SoE.csv"), row.names = TRUE)

res <- run_glmm_contrast(
  prot = prot,
  anno_prot = anno_prot,
  tumor_type = "GBM",
  predictor = "cluster_name_stiff_soft",
  coef_rows = 2,
  calc_r2 = calc_r2_all_models
)
StiffSoft_IDHwt_df <- contrast_res_to_df(res, coef_index = 1, n_coef = 1, protein_ids = rownames(prot))

res <- run_glmm_contrast(
  prot = prot,
  anno_prot = anno_prot,
  tumor_type = "GBM",
  predictor = "cluster_name",
  coef_rows = c(2, 3),
  calc_r2 = calc_r2_all_models
)
SoE_vs_SoF_IDHwt_df <- contrast_res_to_df(res, coef_index = 1, n_coef = 2, protein_ids = rownames(prot))
StE_vs_SoF_IDHwt_df <- contrast_res_to_df(res, coef_index = 2, n_coef = 2, protein_ids = rownames(prot))

res <- run_glmm_contrast(
  prot = prot,
  anno_prot = anno_prot,
  tumor_type = "GBM",
  predictor = "cluster_name_soe_ref",
  coef_rows = 3,
  calc_r2 = calc_r2_all_models
)
StE_vs_SoE_IDHwt_df <- contrast_res_to_df(res, coef_index = 1, n_coef = 1, protein_ids = rownames(prot))

write.csv(StiffSoft_IDHwt_df, file.path(results_dir, "IDHwt_Stiff_vs_Soft.csv"), row.names = TRUE)
write.csv(SoE_vs_SoF_IDHwt_df, file.path(results_dir, "IDHwt_SoE_vs_SoF.csv"), row.names = TRUE)
write.csv(StE_vs_SoF_IDHwt_df, file.path(results_dir, "IDHwt_StE_vs_SoF.csv"), row.names = TRUE)
write.csv(StE_vs_SoE_IDHwt_df, file.path(results_dir, "IDHwt_StE_vs_SoE.csv"), row.names = TRUE)

anno_prot$StE <- as.factor(as.numeric(anno_prot$cluster_name == "Stiff-Elastic"))
anno_prot$SoF <- as.factor(as.numeric(anno_prot$cluster_name == "Soft-Fluidic"))
anno_prot$SoE <- as.factor(as.numeric(anno_prot$cluster_name == "Soft-Elastic"))
cluster_names <- c("StE", "SoF", "SoE")

res_df_list <- run_one_vs_all(
  prot = prot,
  anno_prot = anno_prot,
  tumor_type = "GBM",
  cluster_names = cluster_names,
  calc_r2 = calc_r2_all_models
)

write.csv(res_df_list[["StE"]], file.path(results_dir, "IDHwt_StE_vs_All.csv"), row.names = TRUE)
write.csv(res_df_list[["SoF"]], file.path(results_dir, "IDHwt_SoF_vs_All.csv"), row.names = TRUE)
write.csv(res_df_list[["SoE"]], file.path(results_dir, "IDHwt_SoE_vs_All.csv"), row.names = TRUE)

res_df_list <- run_one_vs_all(
  prot = prot,
  anno_prot = anno_prot,
  tumor_type = "Glioma",
  cluster_names = cluster_names,
  calc_r2 = calc_r2_all_models
)

write.csv(res_df_list[["StE"]], file.path(results_dir, "IDHmut_StE_vs_All.csv"), row.names = TRUE)
write.csv(res_df_list[["SoF"]], file.path(results_dir, "IDHmut_SoF_vs_All.csv"), row.names = TRUE)
write.csv(res_df_list[["SoE"]], file.path(results_dir, "IDHmut_SoE_vs_All.csv"), row.names = TRUE)

file_names <- list.files(results_dir, full.names = FALSE)

all_contrasts_list <- lapply(file_names, function(f) {
  read.csv(file.path(results_dir, f), row.names = 1)
})
lapply(all_contrasts_list, dim)

contrast_names <- gsub(".csv", "", file_names, fixed = TRUE)
names(all_contrasts_list) <- contrast_names

all_contrasts_list <- lapply(all_contrasts_list, function(x) {
  x$padj <- p.adjust(x$pval)
  x
})

de_summary <- lapply(all_contrasts_list, function(x) {
  all_de <- x[x$padj < 0.05, ]
  up_de <- all_de[all_de$coef > 0, ]
  down_de <- all_de[all_de$coef < 0, ]
  c(nrow(all_de), nrow(up_de), nrow(down_de))
})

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
    Direction = recode(
      Direction,
      "up_DE" = "Up-regulated",
      "down_DE" = "Down-regulated"
    ),
    Direction = factor(Direction, levels = c("Down-regulated", "Up-regulated"))
  )

df_plot$contrast <- apply(str_split(df_plot$contrast, "_", Inf, TRUE)[, 2:4], 1, paste0, collapse = "_")
df_plot$IDH.status <- factor(df_plot$IDH.status, levels = c("IDHmut", "IDHwt"))

p <- ggplot(df_plot, aes(x = n, y = contrast, fill = Direction)) +
  geom_col(width = 0.75) +
  facet_wrap(~IDH.status, nrow = 1) +
  scale_fill_manual(values = c("Down-regulated" = "#313695", "Up-regulated" = "#D73027")) +
  labs(
    y = NULL,
    x = "Number of DE genes"
  ) +
  scale_y_discrete(labels = function(x) gsub("VS ", "", gsub(" • ", "\n", x))) +
  theme_paper(12) +
  theme(
    strip.background = element_rect(fill = "grey92", colour = NA),
    axis.text.x = element_text(size = 10),
    legend.position = "bottom"
  )

ggsave(
  plot = p,
  filename = file.path(figure_dir, "DE_protein_numbers.pdf"),
  width = 5,
  height = 3,
  dpi = 700
)

all_contrasts_list <- lapply(all_contrasts_list, function(x) {
  x$Entrez_ID <- mapIds(
    org.Hs.eg.db,
    keys = rownames(x),
    column = "ENTREZID",
    keytype = "UNIPROT",
    multiVals = "first"
  )
  x$GeneSymbol <- mapIds(
    org.Hs.eg.db,
    keys = rownames(x),
    column = "SYMBOL",
    keytype = "UNIPROT",
    multiVals = "first"
  )
  x
})

deseq_style <- function(x) {
  dups <- x$Entrez_ID[duplicated(x$Entrez_ID)]
  x <- x[!(x$Entrez_ID %in% dups), ]
  x <- as.data.frame(x)
  rownames(x) <- x$Entrez_ID
  x %>% dplyr::select(log2FoldChange = coef, padj = padj, symbol = GeneSymbol)
}

all_contrasts_list_deseq2 <- lapply(all_contrasts_list, deseq_style)

lapply(names(all_contrasts_list_deseq2), function(i) {
  write.csv(
    all_contrasts_list_deseq2[[i]],
    file = file.path(deseq_dir, paste0(i, ".csv")),
    row.names = TRUE
  )
})

saveRDS(all_contrasts_list_deseq2, file.path(repo_root, "outputs", "results", "figure_4", "glmm_DEA_deseq2_results.rds"))
saveRDS(all_contrasts_list, file.path(repo_root, "outputs", "results", "figure_4", "glmm_DEA_results.rds"))
