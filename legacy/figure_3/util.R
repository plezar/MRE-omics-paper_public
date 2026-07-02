prep_enrich <- function(res, n = 10, ontology = "BP", clip_width = 42) {
  # ontology can be a vector
  res %>%
    as.data.frame() %>%
    dplyr::filter(ONTOLOGY %in% c(ontology)) %>%
    dplyr::arrange(p.adjust) %>%
    dplyr::slice_head(n = n) %>%
    dplyr::mutate(
      Description = stringr::str_trunc(Description, width = clip_width, side = "right", ellipsis = "..."),
      FDR = pmax(p.adjust, .Machine$double.xmin),
      neglogFDR = -log10(FDR)
    )
}

prep_gsea_barplot_df <- function(gsea_obj,
                                 direction = c("up", "down"),
                                 n_terms = 10,
                                 ontology = "BP",
                                 clip_width = 42) {
  direction <- match.arg(direction)
  if (is.null(gsea_obj)) {
    return(NULL)
  }

  gsea_df <- tryCatch(as.data.frame(gsea_obj), error = function(e) NULL)
  if (is.null(gsea_df) || nrow(gsea_df) == 0) {
    return(NULL)
  }

  gsea_df <- gsea_df %>%
    dplyr::filter(!is.na(NES), !is.na(p.adjust))

  if ("ONTOLOGY" %in% colnames(gsea_df)) {
    gsea_df <- gsea_df %>% dplyr::filter(ONTOLOGY %in% c(ontology))
  }

  if (identical(direction, "up")) {
    gsea_df <- gsea_df %>%
      dplyr::filter(NES > 0) %>%
      dplyr::arrange(p.adjust, dplyr::desc(NES))
  } else {
    gsea_df <- gsea_df %>%
      dplyr::filter(NES < 0) %>%
      dplyr::arrange(p.adjust, NES)
  }

  gsea_df <- gsea_df %>%
    dplyr::slice_head(n = n_terms) %>%
    dplyr::mutate(
      Description = stringr::str_trunc(Description, width = clip_width, side = "right", ellipsis = "..."),
      FDR = pmax(p.adjust, .Machine$double.xmin),
      neglogFDR = -log10(FDR)
    )

  if (nrow(gsea_df) == 0) {
    return(NULL)
  }

  gsea_df
}

make_panel <- function(df,
                       direction = c("down", "up"),
                       fill_low, fill_high,
                       legend_pos = "right",
                       x_breaks = NULL,
                       axis_shrink = 3,
                       show_y_right = FALSE) {
  direction <- match.arg(direction)
  
  df <- df %>%
    mutate(
      FE_signed   = if (direction == "down") -FoldEnrichment else FoldEnrichment,
      Description = forcats::fct_reorder(Description, FE_signed)
    )
  
  # small offset so the label sits just past the bar tip
  max_fe <- max(abs(df$FE_signed), na.rm = TRUE)
  x_off <- 0.02 * max_fe
  
  p <- ggplot(df, aes(x = FE_signed, y = Description, fill = neglogFDR)) +
    geom_col(width = 0.8, color = "black") +
    # put the "y-axis labels" as text at the top edge of each bar (slightly above)
    geom_text(
      data = df,
      aes(
        x = FE_signed + ifelse(direction == "down", -x_off, x_off),
        y = Description,
        label = Description
      ),
      inherit.aes = FALSE,
      size = 3,
      nudge_y = -.1,                         # "top of the bar"
      hjust = if (direction == "down") 1 else 0,
      vjust = 0
    ) +
    scale_fill_gradient(
      low = fill_low, high = fill_high,
      labels = scales::label_number(accuracy = 0.1),
      name = expression(-log[10](P))
    ) +
    theme_cowplot(14) +
    theme(
      axis.title.y = element_blank(),
      axis.text.y  = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line = element_blank(),
      legend.position = legend_pos,
      legend.title = element_text(size = 10),
      legend.text  = element_text(size = 9),
      legend.key.height = grid::unit(7.5, "pt"),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)
      #plot.margin = margin(5.5, 30, 5.5, 5.5)  # room for labels near panel edge
    ) +
    #guides(fill = guide_colorbar(barwidth = unit(10, "pt"))) +
    labs(x = "Fold Enrichment") +
    coord_cartesian(clip = "off")
  
  if (is.null(x_breaks)) {
    max_fe <- ceiling(max(df$FoldEnrichment, na.rm = TRUE))
    
    # if (max_fe < 100) {
    #   x_breaks <- seq(0, max_fe, by = max(1, round(max_fe / 3)))
    # } else {
    #   x_breaks <- seq(0, max_fe, by = max(1, round(max_fe / 2)))
    # }
    x_breaks <- seq(0, max_fe, length.out = 2)
  }
  
  # "Down" extends left, but labels are positive
  if (direction == "down") {
    p <- p +
      scale_x_continuous(
        breaks = -x_breaks,
        labels = x_breaks,
        expand = expansion(mult = c(0.02, 0.02)),
        limits = c(-axis_shrink*max_fe, 0)
      )
  } else {
    p <- p +
      scale_x_continuous(
        breaks = x_breaks,
        labels = x_breaks,
        expand = expansion(mult = c(0.02, 0.02)),
        limits = c(0, axis_shrink*max_fe)
      )
  }
  
  # keep this behavior if you still want; axis labels are hidden anyway
  if (show_y_right) {
    p <- p + scale_y_discrete(position = "right")
  }
  
  p
}

make_panel_nes <- function(df,
                           direction = c("down", "up"),
                           fill_low, fill_high,
                           legend_pos = "right",
                           x_breaks = NULL,
                           axis_shrink = 1.3,
                           show_y_right = FALSE) {
  direction <- match.arg(direction)

  df <- df %>%
    dplyr::mutate(
      Description = forcats::fct_reorder(Description, NES)
    )

  max_nes <- max(abs(df$NES), na.rm = TRUE)
  if (!is.finite(max_nes) || max_nes == 0) {
    max_nes <- 0.1
  }
  x_off <- 0.02 * max_nes

  p <- ggplot(df, aes(x = NES, y = Description, fill = neglogFDR)) +
    geom_col(width = 0.8, color = "black") +
    geom_text(
      data = df,
      aes(
        x = NES + ifelse(direction == "down", -x_off, x_off),
        y = Description,
        label = Description
      ),
      inherit.aes = FALSE,
      size = 3,
      nudge_y = -0.1,
      hjust = if (direction == "down") 1 else 0,
      vjust = 0
    ) +
    scale_fill_gradient(
      low = fill_low, high = fill_high,
      limits = c(6, 8),
      breaks = c(6, 7, 8),
      oob = scales::squish,
      labels = scales::label_number(accuracy = 0.1),
      name = expression(-log[10](P))
    ) +
    theme_cowplot(14) +
    theme(
      axis.title.y = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line = element_blank(),
      legend.position = legend_pos,
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 9),
      legend.key.height = grid::unit(7.5, "pt"),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)
    ) +
    labs(x = "NES")

  nes_min <- min(df$NES, na.rm = TRUE)
  nes_max <- max(df$NES, na.rm = TRUE)
  if (identical(direction, "down")) {
    #x_limits <- c(nes_min * axis_shrink, -1.5)
    x_limits <- c(-8.4, -1.5)
  } else {
    #x_limits <- c(1.5, nes_max * axis_shrink)
    x_limits <- c(1.5, 8)
  }
  if (!all(is.finite(x_limits)) || diff(x_limits) == 0) {
    center <- mean(df$NES, na.rm = TRUE)
    span <- max(abs(df$NES - center), na.rm = TRUE)
    if (!is.finite(span) || span == 0) {
      span <- 0.1
    }
    x_limits <- c(center - span, center + span)
  }

  if (is.null(x_breaks)) {
    x_breaks <- pretty(x_limits, n = 4)
  }
  if (length(x_breaks) == 0) {
    x_breaks <- x_limits
  }

  p <- p +
    scale_x_continuous(
      breaks = x_breaks,
      labels = scales::label_number(accuracy = 0.1),
      expand = expansion(mult = c(0.02, 0.02))
    ) +
    coord_cartesian(xlim = x_limits, clip = "on")

  if (show_y_right) {
    p <- p + scale_y_discrete(position = "right")
  }

  p
}

infer_profile_from_comparison <- function(comparison_name) {
  profile_raw <- sub("Vs.*$", "", comparison_name)
  profile_map <- c(
    SoftElastic = "Soft-Elastic",
    SoftFluidic = "Soft-Fluidic",
    StiffElastic = "Stiff-Elastic",
    StiffFluidic = "Stiff-Fluidic"
  )

  if (profile_raw %in% names(profile_map)) {
    return(unname(profile_map[[profile_raw]]))
  }

  NA_character_
}

safe_simplify <- function(enrich_obj,
                          padj_max = 0.05,
                          simplify_cutoff = 0.7) {
  if (is.null(enrich_obj)) {
    return(NULL)
  }

  enrich_df <- tryCatch(as.data.frame(enrich_obj), error = function(e) NULL)
  if (is.null(enrich_df) || nrow(enrich_df) == 0) {
    return(NULL)
  }

  if ("p.adjust" %in% colnames(enrich_df) && is.finite(padj_max)) {
    keep_idx <- which(!is.na(enrich_df$p.adjust) & enrich_df$p.adjust <= padj_max)
    if (length(keep_idx) == 0) {
      return(NULL)
    }

    if (isS4(enrich_obj) && "result" %in% methods::slotNames(enrich_obj)) {
      enrich_obj@result <- enrich_obj@result[keep_idx, , drop = FALSE]
    } else {
      enrich_df <- enrich_df[keep_idx, , drop = FALSE]
    }
  }

  tryCatch(
    clusterProfiler::simplify(enrich_obj, cutoff = simplify_cutoff),
    error = function(e) enrich_obj
  )
}

resolve_profile_colors <- function(comparison_name) {
  profile <- infer_profile_from_comparison(comparison_name)

  # Fallback if palette vectors are unavailable or profile cannot be inferred.
  color_low <- "#A3C1DA"
  color_high <- "#315B7E"

  palette_low <- get0("palette_mre_profile_low", ifnotfound = NULL, inherits = TRUE)
  palette_high <- get0("palette_mre_profile_high", ifnotfound = NULL, inherits = TRUE)

  if (!is.null(palette_low) &&
      !is.null(palette_high) &&
      !is.na(profile) &&
      profile %in% names(palette_low) &&
      profile %in% names(palette_high)) {
    color_low <- palette_low[[profile]]
    color_high <- palette_high[[profile]]
  }

  list(low = color_low, high = color_high, profile = profile)
}

make_direction_enrichment_barplot <- function(gsea_obj,
                                              comparison_name,
                                              direction = c("up", "down"),
                                              n_terms = 10,
                                              ontology = "BP",
                                              simplify_before_plot = TRUE,
                                              simplify_padj_max = 0.05) {
  direction <- match.arg(direction)
  if (isTRUE(simplify_before_plot)) {
    gsea_obj <- safe_simplify(gsea_obj, padj_max = simplify_padj_max)
  }

  gsea_df <- prep_gsea_barplot_df(
    gsea_obj,
    direction = direction,
    n_terms = n_terms,
    ontology = ontology
  )

  if (is.null(gsea_df)) {
    return(NULL)
  }

  if (identical(direction, "down")) {
    return(
      make_panel_nes(
        gsea_df,
        direction = "down",
        fill_low = "white",
        fill_high = "grey50",
        legend_pos = "left",
        axis_shrink = 2.85,
        show_y_right = FALSE
      ) + xlab(NULL)
    )
  }

  profile_colors <- resolve_profile_colors(comparison_name)
  make_panel_nes(
    gsea_df,
    direction = "up",
    fill_low = profile_colors$low,
    fill_high = profile_colors$high,
    legend_pos = "right",
    axis_shrink = 2.85,
    show_y_right = FALSE
  ) + xlab(NULL)
}

make_enrichment_barplot <- function(gsea_obj,
                                    comparison_name,
                                    n_terms = 10,
                                    ontology = "BP",
                                    simplify_padj_max = 0.05) {
  gsea_obj <- safe_simplify(gsea_obj, padj_max = simplify_padj_max)

  up_plot <- make_direction_enrichment_barplot(
    gsea_obj = gsea_obj,
    comparison_name = comparison_name,
    direction = "up",
    n_terms = n_terms,
    ontology = ontology,
    simplify_before_plot = FALSE,
    simplify_padj_max = simplify_padj_max
  )
  down_plot <- make_direction_enrichment_barplot(
    gsea_obj = gsea_obj,
    comparison_name = comparison_name,
    direction = "down",
    n_terms = n_terms,
    ontology = ontology,
    simplify_before_plot = FALSE,
    simplify_padj_max = simplify_padj_max
  )

  panels <- list()
  if (!is.null(down_plot)) {
    panels[[length(panels) + 1]] <- down_plot
  }
  if (!is.null(up_plot)) {
    panels[[length(panels) + 1]] <- up_plot
  }

  if (length(panels) == 0) {
    return(NULL)
  }
  if (length(panels) == 1) {
    return(panels[[1]])
  }

  patchwork::wrap_plots(panels, ncol = 1)
}

plot_one_enrichment_dir <- function(comparison_dir,
                                    output_dir = "Figure_3/figures/enrichment_barplot",
                                    n_terms = 10,
                                    ontology = "BP",
                                    simplify_padj_max = 0.05) {
  comparison_name <- basename(comparison_dir)
  contrast_group <- basename(dirname(comparison_dir))

  gsea_path <- file.path(comparison_dir, "GSEA", "GO_GSEA_ALL.rds")
  gsea_obj <- if (file.exists(gsea_path)) readRDS(gsea_path) else NULL
  gsea_obj <- safe_simplify(gsea_obj, padj_max = simplify_padj_max)

  up_plot <- make_direction_enrichment_barplot(
    gsea_obj = gsea_obj,
    comparison_name = comparison_name,
    direction = "up",
    n_terms = n_terms,
    ontology = ontology,
    simplify_before_plot = FALSE,
    simplify_padj_max = simplify_padj_max
  )
  down_plot <- make_direction_enrichment_barplot(
    gsea_obj = gsea_obj,
    comparison_name = comparison_name,
    direction = "down",
    n_terms = n_terms,
    ontology = ontology,
    simplify_before_plot = FALSE,
    simplify_padj_max = simplify_padj_max
  )

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  save_one_direction <- function(direction, plot_obj) {
    if (is.null(plot_obj)) {
      return(data.frame(
        group = contrast_group,
        comparison = comparison_name,
        direction = toupper(direction),
        status = "skipped",
        output_file = NA_character_,
        stringsAsFactors = FALSE
      ))
    }

    output_file <- file.path(
      output_dir,
      paste0(contrast_group, "_", comparison_name, "_GO_GSEA_BP_NES_", toupper(direction), "_barplot.pdf")
    )

    ggplot2::ggsave(
      filename = output_file,
      plot = plot_obj,
      width = 3.5,
      height = 2,
      units = "in",
      dpi = 300
    )

    data.frame(
      group = contrast_group,
      comparison = comparison_name,
      direction = toupper(direction),
      status = "saved",
      output_file = output_file,
      stringsAsFactors = FALSE
    )
  }

  dplyr::bind_rows(
    save_one_direction("up", up_plot),
    save_one_direction("down", down_plot)
  )
}

plot_all_enrichment_barplots <- function(results_root = "Figure_3/results/enrichment",
                                         output_dir = "Figure_3/figures/enrichment_barplot",
                                         n_terms = 10,
                                         ontology = "BP",
                                         simplify_padj_max = 0.05) {
  comparison_dirs <- Sys.glob(file.path(results_root, "*", "*"))
  comparison_dirs <- sort(comparison_dirs[file.info(comparison_dirs)$isdir %in% TRUE])

  if (length(comparison_dirs) == 0) {
    stop("No comparison directories found under: ", results_root)
  }

  summary_rows <- lapply(
    comparison_dirs,
    function(comp_dir) {
      plot_one_enrichment_dir(
        comparison_dir = comp_dir,
        output_dir = output_dir,
        n_terms = n_terms,
        ontology = ontology,
        simplify_padj_max = simplify_padj_max
      )
    }
  )

  summary_df <- dplyr::bind_rows(summary_rows)
  saved_n <- sum(summary_df$status == "saved")
  skipped_n <- sum(summary_df$status == "skipped")

  message("Enrichment barplots saved: ", saved_n, "; skipped: ", skipped_n, ".")

  summary_df
}

#' Create a volcano plot for differential expression analysis
#'
#' This function creates a volcano plot to visualize differential expression results,
#' showing the relationship between fold change (x-axis) and statistical significance 
#' (y-axis). Points are colored based on significance thresholds, and the most 
#' significant genes can be labeled.
#'
#' @param results_df Data frame containing differential expression results
#' @param pval_colname Character string specifying the column name for nominal p-values (default: "pval")
#' @param padj_colname Character string specifying the column name for adjusted p-values (default: "padj")
#' @param logfc_colname Character string specifying the column name for log fold change (default: "logFC")
#' @param genesymbol_colname Character string specifying the column name for gene symbols (default: "GeneSymbol")
#' @param title Character string for plot title (default: NULL)
#' @param label_top_n Integer specifying number of top significant genes to label (default: 10)
#' @param plot_nominal_p Logical, if TRUE uses nominal p-values instead of adjusted p-values for y-axis (default: FALSE)
#' @param fc_threshold Numeric threshold for fold change significance (default: 1)
#' @param col_vec Named vector of colors for downregulated (-1), non-significant (0), and upregulated (1) genes
#' @param padj_threshold Numeric threshold for adjusted p-value significance (default: 0.05)
#'
#' @return A ggplot object representing the volcano plot
#' 
#' @details The function categorizes genes into three groups:
#' \itemize{
#'   \item Upregulated: log2FC > fc_threshold AND padj < padj_threshold (color: red)
#'   \item Downregulated: log2FC < -fc_threshold AND padj < padj_threshold (color: blue)
#'   \item Non-significant: all other genes (color: gray)
#' }
#' 
#' @examples
#' # Basic usage
#' volcano_plot(results_df)
#' 
#' # Custom column names and thresholds
#' volcano_plot(results_df, 
#'              logfc_colname = "coef",
#'              padj_colname = "FDR",
#'              fc_threshold = 0.5,
#'              padj_threshold = 0.01)
#'
#' @import ggplot2
#' @import dplyr
#' @import ggrepel
#' @import cowplot
#'
volcano_plot <- function(results_df,
                         pval_colname = "pval",
                         padj_colname = "padj",
                         logfc_colname = "logFC",
                         genesymbol_colname = "GeneSymbol",
                         title = NULL,
                         xlab = expression(log[2](FC)),
                         ylab = expression(-log[10](P)),
                         label_top_n = 10,
                         fc_threshold = 1,
                         ylim_min = 0,
                         hline = TRUE,
                         genes_to_label = NULL,
                         ggrepel_max_overlaps = 5,
                         ggrepel_force = 50,
                         ylim_max,
                         xlim_min,
                         xlim_max,
                         col_vec = setNames(c("#377EB8", "#d3d3d3", "#E41A1C"), 
                                            c(-1, 0, 1)),
                         rect_col_vec = setNames(c("#377EB8", "#d3d3d3", "#E41A1C"), 
                                                 c(-1, 0, 1)),
                         padj_threshold = 0.05) {
  
  # Load required libraries
  library(ggplot2)
  library(dplyr)
  library(ggrepel)
  library(cowplot)
  
  if (is.null(genes_to_label)) {
    genes_to_label <- results_df[[genesymbol_colname]]
  }
  
  # Prepare data with transformed variables and significance classification
  results_df_sub <- results_df %>%
    mutate(
      logPnominal = -log10(.data[[pval_colname]]),
      logP = -log10(.data[[padj_colname]]),
      log2FoldChange = .data[[logfc_colname]],
      gene_name = .data[[genesymbol_colname]],
      DE = case_when(
        log2FoldChange > fc_threshold & .data[[padj_colname]] < padj_threshold ~ 1,
        log2FoldChange < -fc_threshold & .data[[padj_colname]] < padj_threshold ~ -1,
        TRUE ~ 0
      )
    )

  x_breaks <- sort(unique(c(xlim_min, 0, xlim_max)))
  x_breaks <- x_breaks[is.finite(x_breaks) & x_breaks >= xlim_min & x_breaks <= xlim_max]
  if (length(x_breaks) == 0) {
    x_breaks <- c(xlim_min, xlim_max)
  }
  
  # Use adjusted p-values (FDR)
  p <- ggplot(results_df_sub %>%
                arrange(desc(.data[[padj_colname]])),
              aes(x = log2FoldChange, y = logP, color = factor(DE))) +
    ## Right-upper (Up DEGs)
    annotate(
      "rect",
      xmin =  fc_threshold, xmax =  Inf,
      ymin = -log10(padj_threshold), ymax = Inf,
      fill  = rect_col_vec[[as.character(1)]],  # adjust if your "up" label isn't 1
      alpha = 0.50,
      colour = NA
    ) +
    ## Left-upper (Down DEGs)
    annotate(
      "rect",
      xmin = -Inf, xmax = -fc_threshold,
      ymin = -log10(padj_threshold), ymax = Inf,
      fill  = rect_col_vec[[as.character(-1)]], # adjust if your "down" label isn't -1
      alpha = 0.50,
      colour = NA
    ) +
    geom_point(size = 0.0001)

    if (hline) {
      p <- p + geom_hline(yintercept = -log10(padj_threshold), lty = "dashed", color = "black")
    }

    p <- p +
      geom_text_repel(
        data = results_df_sub %>%
          filter(gene_name %in% genes_to_label) %>%
          filter(DE != 0) %>%
          arrange(desc(logP)) %>%
          head(label_top_n),
        aes(x = log2FoldChange, y = logP, label = gene_name),
        min.segment.length = 0,
        seed = 3,
        force = ggrepel_force,
        box.padding = 0.2,
        show.legend = FALSE,
        max.overlaps = ggrepel_max_overlaps,
        size = 4
      ) +
      scale_y_continuous(
        expand = c(0, 0),
        limits = c(ylim_min, ylim_max)
      ) +
    scale_x_continuous(
      expand = c(0, 0),
      limits = c(xlim_min, xlim_max),
      breaks = x_breaks,
      labels = scales::label_number(accuracy = 1)
    ) +
      #coord_flip() +
      scale_color_manual(values = col_vec[names(col_vec) %in% unique(results_df_sub$DE)]) +
      theme_cowplot(12) +
      labs(x = xlab, y = ylab) +
      ggtitle(title) +
      theme(legend.position = "none",
            axis.line = element_blank(),
            axis.title = element_text(size = 12),
            panel.border = element_rect(color = "black", fill = NA, linewidth = 1))
  
  return(p)
}

# ==============================================================================
# Per-sample ridge projection: infer Z (K x N) given
#   W (features x K) and X (features x N) with missing values allowed.
#
# Model:  x ≈ W z
# Ridge:  ẑ = (WᵀW + λI)⁻¹ Wᵀx
# With NAs: solve per sample using only observed features.
# ==============================================================================

per_sample_ridge_project <- function(W, X, lambda = 1e-3, min_obs = NULL) {
  # W: features x K matrix (rownames = feature IDs)
  # X: features x N matrix (rownames must match W, cols = samples)
  # lambda: ridge penalty (stability)
  # min_obs: minimum observed features required (default = 2*K)
  
  stopifnot(is.matrix(W), is.matrix(X))
  stopifnot(all(rownames(W) == rownames(X)))
  
  K <- ncol(W)
  N <- ncol(X)
  if (is.null(min_obs)) min_obs <- 2 * K
  
  Z <- matrix(NA_real_, nrow = K, ncol = N)
  rownames(Z) <- colnames(W)
  colnames(Z) <- colnames(X)
  
  I_K <- diag(K)
  
  for (j in seq_len(N)) {
    x <- X[, j]
    
    ok <- !is.na(x)
    n_ok <- sum(ok)
    
    # skip if too few observed features
    if (n_ok < min_obs) next
    
    Wj <- W[ok, , drop = FALSE]
    xj <- x[ok]
    
    # ridge solve: (WᵀW + λI) z = Wᵀx
    A <- crossprod(Wj) + lambda * I_K      # K x K
    b <- crossprod(Wj, xj)                 # K x 1
    
    Z[, j] <- solve(A, b)
  }
  
  return(Z)
}
