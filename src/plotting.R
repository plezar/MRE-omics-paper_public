label_names <- function(label_group, label_data = labels) {
  purrr::map_chr(label_data[[label_group]], "name")
}

label_palette <- function(label_group, label_data = labels) {
  values <- purrr::map_chr(label_data[[label_group]], "color")
  names(values) <- label_names(label_group, label_data = label_data)
  values
}

theme_paper <- function(font_size = 12) {
  cowplot::theme_cowplot(font_size) +
    ggplot2::theme(
      axis.line = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.75),
      strip.background = ggplot2::element_rect(fill = "white", color = "white"),
      strip.text = ggplot2::element_text(face = "bold", size = 10)
    )
}

palette_mre_profile <- c(
  "Soft-Elastic" = "#B8860B",
  "Soft-Fluidic" = "#4682B4",
  "Stiff-Elastic" = "#B22222",
  "Stiff-Fluidic" = "#2E8B57"
)

palette_mre_profile_low <- c(
  "Soft-Elastic" = "#DCC285",
  "Soft-Fluidic" = "#A3C1DA",
  "Stiff-Elastic" = "#D99191",
  "Stiff-Fluidic" = "#97C5AB"
)

palette_mre_profile_high <- c(
  "Soft-Elastic" = "#815E08",
  "Soft-Fluidic" = "#315B7E",
  "Stiff-Elastic" = "#7D1818",
  "Stiff-Fluidic" = "#20613D"
)

palette_stiff_soft <- c(
  "Soft" = "grey50",
  "Stiff" = "#B22222"
)

palette_elastic_fluidic <- c(
  "Elastic" = "grey50",
  "Fluidic" = "#4682B4"
)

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
                         col_vec = setNames(c("#377EB8", "#d3d3d3", "#E41A1C"), c(-1, 0, 1)),
                         rect_col_vec = setNames(c("#377EB8", "#d3d3d3", "#E41A1C"), c(-1, 0, 1)),
                         padj_threshold = 0.05) {
  if (is.null(genes_to_label)) {
    genes_to_label <- results_df[[genesymbol_colname]]
  }

  results_df_sub <- results_df %>%
    dplyr::mutate(
      logPnominal = -log10(.data[[pval_colname]]),
      logP = -log10(.data[[padj_colname]]),
      log2FoldChange = .data[[logfc_colname]],
      gene_name = .data[[genesymbol_colname]],
      DE = dplyr::case_when(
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

  p <- ggplot2::ggplot(
    results_df_sub %>% dplyr::arrange(dplyr::desc(.data[[padj_colname]])),
    ggplot2::aes(x = log2FoldChange, y = logP, color = factor(DE))
  ) +
    ggplot2::annotate(
      "rect",
      xmin = fc_threshold,
      xmax = Inf,
      ymin = -log10(padj_threshold),
      ymax = Inf,
      fill = rect_col_vec[[as.character(1)]],
      alpha = 0.25,
      colour = NA
    ) +
    ggplot2::annotate(
      "rect",
      xmin = -Inf,
      xmax = -fc_threshold,
      ymin = -log10(padj_threshold),
      ymax = Inf,
      fill = rect_col_vec[[as.character(-1)]],
      alpha = 0.25,
      colour = NA
    ) +
    ggplot2::geom_point(size = 0.0001)

  if (hline) {
    p <- p + ggplot2::geom_hline(yintercept = -log10(padj_threshold), lty = "dashed", color = "black")
  }

  p +
    ggrepel::geom_text_repel(
      data = results_df_sub %>%
        dplyr::filter(gene_name %in% genes_to_label) %>%
        dplyr::filter(DE != 0) %>%
        dplyr::arrange(dplyr::desc(logP)) %>%
        utils::head(label_top_n),
      ggplot2::aes(x = log2FoldChange, y = logP, label = gene_name),
      min.segment.length = 0,
      seed = 3,
      force = ggrepel_force,
      box.padding = 0.2,
      show.legend = FALSE,
      max.overlaps = ggrepel_max_overlaps,
      size = 4
    ) +
    ggplot2::scale_y_continuous(
      expand = c(0, 0),
      limits = c(ylim_min, ylim_max)
    ) +
    ggplot2::scale_x_continuous(
      expand = c(0, 0),
      limits = c(xlim_min, xlim_max),
      breaks = x_breaks,
      labels = scales::label_number(accuracy = 1)
    ) +
    ggplot2::scale_color_manual(values = col_vec[names(col_vec) %in% unique(results_df_sub$DE)]) +
    cowplot::theme_cowplot(12) +
    ggplot2::labs(x = xlab, y = ylab) +
    ggplot2::ggtitle(title) +
    ggplot2::theme(
      legend.position = "none",
      axis.line = ggplot2::element_blank(),
      axis.title = ggplot2::element_text(size = 12),
      panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 1)
    )
}
