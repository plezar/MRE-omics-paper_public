#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(DESeq2)
  library(GSVA)
  library(survival)
  library(ggplot2)
  library(cowplot)
  library(patchwork)
})

km_plot_width <- 2.81
km_plot_height <- 3.25
cox_plot_width <- 3.33
cox_plot_min_height <- 1.45
cox_plot_height_per_term <- 0.18
cox_plot_height_padding <- 0.65

if (!exists("project_root", inherits = FALSE)) {
  script_source <- sys.frames()[[1]]$ofile
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (!is.null(script_source)) {
    script_path <- normalizePath(script_source, mustWork = TRUE)
  } else if (length(file_arg) > 0) {
    script_path <- normalizePath(sub("^--file=", "", file_arg[1]), mustWork = FALSE)
  } else {
    script_path <- normalizePath("figure_3/07_ssgsea_survival_analysis.R", mustWork = FALSE)
  }
  project_root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)
}

source(file.path(project_root, "src", "plotting.R"))
source(file.path(project_root, "src", "06_define_gene_signatures.R"))

get_filtered_vsd <- function(dds) {
  keep <- rowSums(assay(dds) >= 10) >= 0.05 * ncol(dds)
  assay(vst(dds[keep, ]))
}

filter_gene_sets <- function(gene_sets, expr_rownames, min_overlap = 2) {
  gene_sets <- lapply(gene_sets, unique)
  gene_sets <- gene_sets[lengths(gene_sets) > 0]
  gene_sets[sapply(gene_sets, function(x) sum(x %in% expr_rownames) >= min_overlap)]
}

score_ssgsea <- function(vsd_mat, gene_sets) {
  use_sets <- filter_gene_sets(gene_sets, rownames(vsd_mat))
  if (length(use_sets) == 0) {
    stop("No gene set has enough overlap with expression matrix.")
  }
  as.data.frame(t(gsva(ssgseaParam(vsd_mat, use_sets))))
}

tidy_survfit <- function(fit_obj) {
  s <- summary(fit_obj)
  if (length(s$time) == 0) {
    return(data.frame())
  }

  strata <- s$strata
  if (is.null(strata)) {
    strata <- rep("All", length(s$time))
  }
  strata <- sub("^.*=", "", as.character(strata))

  out <- data.frame(
    time = s$time,
    surv = s$surv,
    strata = strata,
    stringsAsFactors = FALSE
  )
  starts <- data.frame(
    time = 0,
    surv = 1,
    strata = unique(strata),
    stringsAsFactors = FALSE
  )
  out <- rbind(starts, out)
  out[order(out$strata, out$time), , drop = FALSE]
}

get_survfit_df <- function(fit_obj) {
  s <- summary(fit_obj)
  if (length(s$time) == 0) {
    return(data.frame())
  }

  strata <- s$strata
  if (is.null(strata)) {
    strata <- rep("All", length(s$time))
  }
  strata <- sub("^.*=", "", as.character(strata))

  out <- data.frame(
    time = s$time,
    surv = s$surv,
    lower = s$lower,
    upper = s$upper,
    strata = strata,
    stringsAsFactors = FALSE
  )
  starts <- data.frame(
    time = 0,
    surv = 1,
    lower = 1,
    upper = 1,
    strata = unique(strata),
    stringsAsFactors = FALSE
  )
  out <- rbind(starts, out)
  out[order(out$strata, out$time), , drop = FALSE]
}

get_risk_table_df <- function(fit_obj, times) {
  rs <- summary(fit_obj, times = times, extend = TRUE)
  strata <- rs$strata
  if (is.null(strata)) {
    strata <- rep("All", length(rs$time))
  }
  strata <- sub("^.*=", "", as.character(strata))

  data.frame(
    time = rs$time,
    n_risk = rs$n.risk,
    strata = strata,
    stringsAsFactors = FALSE
  )
}

get_high_color <- function(score_name, color_map = palette_mre_profile) {
  state_map <- c(
    "StE" = "Stiff-Elastic",
    "SoF" = "Soft-Fluidic",
    "SoE" = "Soft-Elastic",
    "St" = "Stiff-Elastic"
  )
  state_name <- state_map[[score_name]]
  if (is.null(state_name) || is.na(state_name) || !state_name %in% names(color_map)) {
    return("black")
  }
  unname(color_map[[state_name]])
}

get_cox_term_color <- function(term, is_sig) {
  if (grepl("^StE_strataHIGH$", term)) {
    return(unname(palette_mre_profile[["Stiff-Elastic"]]))
  }
  if (grepl("^SoF_strataHIGH$", term)) {
    return(unname(palette_mre_profile[["Soft-Fluidic"]]))
  }
  if (grepl("^SoE_strataHIGH$", term)) {
    return(unname(palette_mre_profile[["Soft-Elastic"]]))
  }
  if (grepl("^St_strataHIGH$", term)) {
    return(unname(palette_mre_profile[["Stiff-Elastic"]]))
  }
  if (isTRUE(is_sig)) {
    return("black")
  }
  "grey70"
}

standardize_cox_term <- function(term) {
  if (grepl("_strataHIGH$", term)) {
    return("SignatureHIGH")
  }
  if (grepl("^(Age|age_at_diagnosis)$", term)) {
    return("Age")
  }
  if (grepl("^(Gender|gender|paper_Gender|sex_at_birth)", term)) {
    return("GenderMale")
  }
  if (grepl("(MGMTp_methylation_status|paper_MGMT\\.promoter\\.status)", term)) {
    if (grepl("un|non", term, ignore.case = TRUE)) {
      return("MGMT_Unmethylated")
    }
    if (grepl("methyl", term, ignore.case = TRUE)) {
      return("MGMT_Methylated")
    }
    return("MGMT_Methylated")
  }
  if (grepl("^(Grade|paper_Grade|tumor_grade)", term, ignore.case = TRUE)) {
    if (grepl("IV|4", term, ignore.case = TRUE)) {
      return("GradeWHO IV")
    }
    if (grepl("III|3", term, ignore.case = TRUE)) {
      return("GradeWHO III")
    }
    if (grepl("II|2", term, ignore.case = TRUE)) {
      return("GradeWHO II")
    }
  }
  term
}

save_km_plot <- function(
  df,
  time_col,
  event_col,
  strata_col,
  file_prefix,
  output_dir,
  high_color,
  plot_width = km_plot_width,
  plot_height = km_plot_height
) {
  km_df <- df[complete.cases(df[, c(time_col, event_col, strata_col)]), , drop = FALSE]
  if (nrow(km_df) < 5 || length(unique(km_df[[strata_col]])) < 2) {
    message("Skipping KM for ", file_prefix, " (insufficient data).")
    return(invisible(NULL))
  }

  fit_formula <- as.formula(paste0("Surv(", time_col, ", ", event_col, ") ~ ", strata_col))
  fit <- survfit(fit_formula, data = km_df)
  sd_fit <- survdiff(fit_formula, data = km_df)
  p_val <- 1 - pchisq(sd_fit$chisq, length(sd_fit$n) - 1)
  p_val_label <- paste0("p = ", format.pval(p_val, digits = 2, eps = 1e-4))
  time_label <- "Time (months)"

  plot_df <- get_survfit_df(fit)
  if (nrow(plot_df) == 0) {
    message("Skipping KM for ", file_prefix, " (empty survfit).")
    return(invisible(NULL))
  }
  plot_df$strata <- factor(plot_df$strata)

  max_time <- max(plot_df$time, na.rm = TRUE)
  risk_times <- pretty(c(0, max_time), n = 6)
  risk_times <- risk_times[risk_times >= 0 & risk_times <= max_time]
  if (length(risk_times) < 2) {
    risk_times <- c(0, max_time)
  }

  risk_df <- get_risk_table_df(fit, risk_times)
  risk_df$strata <- factor(risk_df$strata, levels = rev(levels(plot_df$strata)))
  risk_df$label <- as.character(risk_df$n_risk)

  median_tbl <- suppressWarnings(as.data.frame(summary(fit)$table))
  if (!is.null(dim(median_tbl))) {
    median_tbl$strata <- sub("^.*=", "", rownames(median_tbl))
    med_col <- if ("median" %in% colnames(median_tbl)) "median" else NA_character_
    if (!is.na(med_col)) {
      median_tbl$median_time <- as.numeric(median_tbl[[med_col]])
      median_tbl <- median_tbl[is.finite(median_tbl$median_time), , drop = FALSE]
    } else {
      median_tbl <- median_tbl[0, , drop = FALSE]
    }
  } else {
    median_tbl <- data.frame()
  }

  km_row <- ggplot(plot_df, aes(x = time, y = surv, color = strata, fill = strata)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.15, color = NA, na.rm = TRUE) +
    geom_step(linewidth = 0.9, na.rm = TRUE) +
    scale_color_manual(values = c("HIGH" = high_color, "LOW" = "grey30")) +
    scale_fill_manual(values = c("HIGH" = high_color, "LOW" = "grey30")) +
    scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0, 0.02))) +
    labs(
      x = time_label,
      y = NULL,
      color = NULL,
      title = paste0(file_prefix, " KM")
    ) +
    annotate("text", x = max_time * 0.48, y = 0.85, label = p_val_label, hjust = 0, size = 4) +
    theme_cowplot(12) +
    theme(
      axis.line = element_blank(),
      axis.title = element_blank(),
      axis.text.x = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
      legend.position = "top"
    )

  if (nrow(median_tbl) > 0) {
    km_row <- km_row +
      geom_segment(
        data = median_tbl,
        aes(x = 0, xend = median_time, y = 0.5, yend = 0.5, color = strata),
        inherit.aes = FALSE,
        linetype = "dashed",
        linewidth = 0.4,
        alpha = 0.7
      ) +
      geom_segment(
        data = median_tbl,
        aes(x = median_time, xend = median_time, y = 0, yend = 0.5, color = strata),
        inherit.aes = FALSE,
        linetype = "dashed",
        linewidth = 0.4,
        alpha = 0.7
      )
  }

  rt_row <- ggplot(risk_df, aes(x = time, y = strata, label = label)) +
    geom_text(size = 2.5) +
    scale_y_discrete(drop = FALSE) +
    labs(
      x = time_label,
      y = "Number at risk"
    ) +
    theme_cowplot(12) +
    theme(
      axis.line = element_blank(),
      axis.title = element_text(size = 12),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 1),

    )

  p <- km_row / rt_row + plot_layout(heights = c(4.25, 1))

  ggsave(
    plot = p,
    filename = paste0(file_prefix, "_KM_ssGSEA.pdf"),
    path = output_dir,
    width = plot_width,
    height = plot_height,
    dpi = 700
  )
}

save_cox_outputs <- function(
  df,
  time_col,
  event_col,
  strata_col,
  adjust_covars,
  file_prefix,
  output_dir,
  cox_width = cox_plot_width,
  cox_height = NULL,
  hr_xlim = c(0.2, 600),
  cox_label_spacing = FALSE
) {
  covars <- adjust_covars[adjust_covars %in% colnames(df)]
  keep_cols <- c(time_col, event_col, strata_col, covars)
  cox_df <- df[complete.cases(df[, keep_cols, drop = FALSE]), keep_cols, drop = FALSE]

  if (nrow(cox_df) < 10 || length(unique(cox_df[[event_col]])) < 2) {
    message("Skipping CoxPH for ", file_prefix, " (insufficient data).")
    return(invisible(NULL))
  }

  covars <- covars[sapply(covars, function(x) length(unique(cox_df[[x]])) > 1)]
  fit_terms <- c(strata_col, covars)
  fit_formula <- as.formula(
    paste0("Surv(", time_col, ", ", event_col, ") ~ ", paste(fit_terms, collapse = " + "))
  )

  fit <- tryCatch(coxph(fit_formula, data = cox_df), error = function(e) NULL)
  if (is.null(fit)) {
    message("Skipping CoxPH for ", file_prefix, " (model fitting failed).")
    return(invisible(NULL))
  }

  sm <- summary(fit)
  coef_df <- as.data.frame(sm$coefficients)
  ci_df <- as.data.frame(sm$conf.int)
  res <- data.frame(
    term = rownames(coef_df),
    hr = ci_df$`exp(coef)`,
    lower95 = ci_df$`lower .95`,
    upper95 = ci_df$`upper .95`,
    pvalue = coef_df$`Pr(>|z|)`,
    row.names = NULL,
    check.names = FALSE
  )

  write.csv(
    res,
    file.path(output_dir, paste0(file_prefix, "_CoxPH_ssGSEA_summary.csv")),
    row.names = FALSE
  )

  res$term_label <- vapply(res$term, standardize_cox_term, FUN.VALUE = character(1))
  if (isTRUE(cox_label_spacing)) {
    res$term_label <- sub("^(Signature|Gender)(HIGH|Male)$", "\\1 \\2", res$term_label)
  }
  res$is_sig <- res$pvalue < 0.1
  res$p_label <- ifelse(res$is_sig, paste0("p=", signif(res$pvalue, 2)), "")
  res$term_color <- vapply(
    seq_len(nrow(res)),
    function(i) get_cox_term_color(res$term[i], res$is_sig[i]),
    FUN.VALUE = character(1)
  )
  finite_upper <- res$upper95[is.finite(res$upper95) & res$upper95 > 0]
  finite_lower <- res$lower95[is.finite(res$lower95) & res$lower95 > 0]
  y_upper_lim <- if (length(finite_upper) > 0) max(finite_upper) * 1.45 else 2
  y_lower_lim <- if (length(finite_lower) > 0) min(finite_lower) * 0.9 else 0.3

  res_plot <- res
  res_plot$term_id <- factor(res_plot$term, levels = rev(res_plot$term))
  term_labels <- setNames(res_plot$term_label, res_plot$term)
  plot_height <- max(cox_plot_min_height, cox_plot_height_per_term * nrow(res_plot) + cox_plot_height_padding)

  p <- ggplot(res_plot, aes(x = term_id, y = hr, ymin = lower95, ymax = upper95)) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "black") +
    geom_pointrange(aes(color = term_color), size = 0.35, na.rm = TRUE) +
    geom_text(
      aes(y = pmax(y_upper_lim * 0.95, upper95 * 1.12), label = p_label, color = term_color),
      size = 3,
      hjust = 0,
      na.rm = TRUE
    ) +
    scale_color_identity(guide = "none") +
    coord_flip() +
    scale_x_discrete(labels = term_labels, drop = FALSE) +
  scale_y_log10(limits = hr_xlim, breaks = c(1, 10)) +
    labs(
      x = NULL,
      y = "Hazard ratio (log scale)",
      title = paste0(file_prefix, " CoxPH")
    ) +
    theme_paper(12)

  ggsave(
    plot = p,
    filename = paste0(file_prefix, "_CoxPH_ssGSEA.pdf"),
    path = output_dir,
    width = cox_width,
    height = if (is.null(cox_height)) plot_height else cox_height,
    dpi = 700
  )
}

run_cgga_survival <- function(
  dds,
  subset_idx,
  gene_sets,
  cohort_label,
  output_dir,
  color_map = NULL,
  plot_width = km_plot_width,
  plot_height = km_plot_height,
  cox_width = cox_plot_width,
  cox_height = NULL,
  hr_xlim = c(0.2, 600),
  cox_label_spacing = FALSE
) {
  if (sum(subset_idx, na.rm = TRUE) < 10) {
    message("Skipping ", cohort_label, " (too few samples).")
    return(invisible(NULL))
  }

  dds_sub <- dds[, subset_idx]
  vsd_sub <- get_filtered_vsd(dds_sub)
  scores <- score_ssgsea(vsd_sub, gene_sets)

  meta <- as.data.frame(colData(dds_sub))
  meta$OS <- suppressWarnings(as.numeric(meta$OS))
  meta$OS_months <- meta$OS / 30.44
  meta$OS_event <- suppressWarnings(as.numeric(meta$Censor..alive.0..dead.1.))
  analysis_df <- cbind(scores, meta)

  for (score_name in colnames(scores)) {
    cutoff <- stats::quantile(analysis_df[[score_name]], 0.5, na.rm = TRUE)
    strata_col <- paste0(score_name, "_strata")
    analysis_df[[strata_col]] <- ifelse(analysis_df[[score_name]] >= cutoff, "HIGH", "LOW")
    analysis_df[[strata_col]] <- factor(analysis_df[[strata_col]], levels = c("LOW", "HIGH"))
    file_prefix <- paste0(cohort_label, "_", score_name)
    if (is.null(color_map)) {
      high_color <- get_high_color(score_name)
    } else {
      high_color <- get_high_color(score_name, color_map = color_map)
    }

    save_km_plot(
      analysis_df,
      "OS_months",
      "OS_event",
      strata_col,
      file_prefix,
      output_dir,
      high_color,
      plot_width,
      plot_height
    )
    save_cox_outputs(
      analysis_df,
      "OS_months",
      "OS_event",
      strata_col,
      c("Age", "Gender", "MGMTp_methylation_status", "Grade"),
      file_prefix,
      output_dir,
      cox_width,
      cox_height,
      hr_xlim,
      cox_label_spacing
    )
  }
}

run_tcga_survival <- function(
  dds,
  gene_sets,
  cohort_label,
  output_dir,
  color_map = NULL,
  plot_width = km_plot_width,
  plot_height = km_plot_height,
  cox_width = cox_plot_width,
  cox_height = NULL,
  hr_xlim = c(0.2, 600),
  cox_label_spacing = FALSE
) {
  vsd_mat <- get_filtered_vsd(dds)
  scores <- score_ssgsea(vsd_mat, gene_sets)

  meta <- as.data.frame(colData(dds))
  meta$OS_days <- suppressWarnings(as.numeric(meta$OS_days))
  meta$OS_months <- meta$OS_days / 30.44
  meta$OS_event <- as.numeric(as.logical(meta$OS_event))
  if (all(c("PFS_months", "PFS_event") %in% colnames(meta))) {
    meta$PFS_months <- suppressWarnings(as.numeric(meta$PFS_months))
    meta$PFS_event <- as.numeric(as.logical(meta$PFS_event))
  }
  analysis_df <- cbind(scores, meta)

  for (score_name in colnames(scores)) {
    cutoff <- stats::quantile(analysis_df[[score_name]], 0.5, na.rm = TRUE)
    strata_col <- paste0(score_name, "_strata")
    analysis_df[[strata_col]] <- ifelse(analysis_df[[score_name]] >= cutoff, "HIGH", "LOW")
    analysis_df[[strata_col]] <- factor(analysis_df[[strata_col]], levels = c("LOW", "HIGH"))
    file_prefix <- paste0(cohort_label, "_", score_name)
    if (is.null(color_map)) {
      high_color <- get_high_color(score_name)
    } else {
      high_color <- get_high_color(score_name, color_map = color_map)
    }

    save_km_plot(
      analysis_df,
      "OS_months",
      "OS_event",
      strata_col,
      file_prefix,
      output_dir,
      high_color,
      plot_width,
      plot_height
    )
    save_cox_outputs(
      analysis_df,
      "OS_months",
      "OS_event",
      strata_col,
      c("age_at_diagnosis", "paper_Gender", "paper_MGMT.promoter.status", "paper_Grade"),
      file_prefix,
      output_dir,
      cox_width,
      cox_height,
      hr_xlim,
      cox_label_spacing
    )

    if (all(c("PFS_months", "PFS_event") %in% colnames(analysis_df))) {
      pfs_prefix <- paste0(file_prefix, "_PFS")

      save_km_plot(
        analysis_df,
        "PFS_months",
        "PFS_event",
        strata_col,
        pfs_prefix,
        output_dir,
        high_color,
        plot_width,
        plot_height
      )
      save_cox_outputs(
        analysis_df,
        "PFS_months",
        "PFS_event",
        strata_col,
        c("age_at_diagnosis", "paper_Gender", "paper_MGMT.promoter.status", "paper_Grade"),
        pfs_prefix,
        output_dir,
        cox_width,
        cox_height,
        hr_xlim,
        cox_label_spacing
      )

      if (cohort_label == "TCGA_GBM" && "paper_MGMT.promoter.status" %in% colnames(analysis_df)) {
        mgmt_status <- tolower(as.character(analysis_df$paper_MGMT.promoter.status))
        mgmt_groups <- list(
          MGMT_Methylated = !is.na(mgmt_status) & !grepl("un|non", mgmt_status) & grepl("methyl", mgmt_status),
          MGMT_Unmethylated = !is.na(mgmt_status) & grepl("un|non", mgmt_status) & grepl("methyl", mgmt_status)
        )

        for (mgmt_name in names(mgmt_groups)) {
          mgmt_df <- analysis_df[mgmt_groups[[mgmt_name]], , drop = FALSE]
          if (nrow(mgmt_df) < 5) {
            message("Skipping PFS for ", pfs_prefix, "_", mgmt_name, " (too few samples).")
            next
          }

          mgmt_cutoff <- stats::quantile(mgmt_df[[score_name]], 0.5, na.rm = TRUE)
          mgmt_df[[strata_col]] <- ifelse(mgmt_df[[score_name]] >= mgmt_cutoff, "HIGH", "LOW")
          mgmt_df[[strata_col]] <- factor(mgmt_df[[strata_col]], levels = c("LOW", "HIGH"))
          mgmt_prefix <- paste0(pfs_prefix, "_", mgmt_name)

          save_km_plot(
            mgmt_df,
            "PFS_months",
            "PFS_event",
            strata_col,
            mgmt_prefix,
            output_dir,
            high_color,
            plot_width,
            plot_height
          )
          save_cox_outputs(
            mgmt_df,
            "PFS_months",
            "PFS_event",
            strata_col,
            c("age_at_diagnosis", "paper_Gender", "paper_Grade"),
            mgmt_prefix,
            output_dir,
            cox_width,
            cox_height,
            hr_xlim,
            cox_label_spacing
          )
        }
      }
    }
  }
}

run_ssgsea_survival <- function(
  run_cgga = TRUE,
  run_tcga = TRUE,
  output_dir = file.path(project_root, "outputs", "figures", "figure_3", "survival_ssgsea"),
  data_dir = file.path(project_root, "data", "intermediate", "figure_3", "survival"),
  n_genes = 50
) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  sig <- define_gene_signatures(
    output_dir = file.path(project_root, "outputs", "results", "figure_3"),
    n_genes = n_genes,
    save_outputs = TRUE
  )

  if (isTRUE(run_cgga)) {
    dds_325 <- readRDS(file.path(data_dir, "CGGA-325.rds"))
    dds_693 <- readRDS(file.path(data_dir, "CGGA-693.rds"))

    dds_325 <- dds_325[, !is.na(dds_325$IDH_mutation_status)]
    dds_693 <- dds_693[, !is.na(dds_693$IDH_mutation_status)]

    run_cgga_survival(dds_325, dds_325$IDH_mutation_status == "Mutant", sig$mut_uniq_symbol, "CGGA325_IDHmut", output_dir)
    run_cgga_survival(dds_325, dds_325$IDH_mutation_status == "Wildtype", sig$wt_uniq_symbol, "CGGA325_IDHwt", output_dir)
    run_cgga_survival(dds_693, dds_693$IDH_mutation_status == "Mutant", sig$mut_uniq_symbol, "CGGA693_IDHmut", output_dir)
    run_cgga_survival(dds_693, dds_693$IDH_mutation_status == "Wildtype", sig$wt_uniq_symbol, "CGGA693_IDHwt", output_dir)
  }

  if (isTRUE(run_tcga)) {
    dds_gbm <- readRDS(file.path(data_dir, "TCGA-GBM.rds"))
    dds_lgg <- readRDS(file.path(data_dir, "TCGA-LGG.rds"))
    run_tcga_survival(dds_lgg, sig$mut_uniq_ens, "TCGA_LGG", output_dir)
    run_tcga_survival(dds_gbm, sig$wt_uniq_ens, "TCGA_GBM", output_dir)
  }

  invisible(TRUE)
}

if (sys.nframe() == 0) {
  run_ssgsea_survival(run_cgga = TRUE, run_tcga = TRUE)
}
