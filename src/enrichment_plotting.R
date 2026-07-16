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

prep_enrich <- function(res, n = 10, ontology = "BP", clip_width = 42) {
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

make_panel <- function(df,
                       direction = c("down", "up"),
                       fill_low,
                       fill_high,
                       legend_pos = "right",
                       x_breaks = NULL,
                       axis_shrink = 3,
                       x_offset_fraction = 0.02,
                       show_y_right = FALSE) {
  direction <- match.arg(direction)

  df <- df %>%
    mutate(
      FE_signed = if (direction == "down") -FoldEnrichment else FoldEnrichment,
      Description = forcats::fct_reorder(Description, FE_signed)
    )

  max_fe <- max(abs(df$FE_signed), na.rm = TRUE)
  x_off <- x_offset_fraction * max_fe

  p <- ggplot(df, aes(x = FE_signed, y = Description, fill = neglogFDR)) +
    geom_col(width = 0.8, color = "black") +
    geom_text(
      data = df,
      aes(
        x = FE_signed + ifelse(direction == "down", -x_off, x_off),
        y = Description,
        label = Description
      ),
      inherit.aes = FALSE,
      size = 3.5,
      nudge_y = -0.2,
      hjust = if (direction == "down") 1 else 0,
      vjust = 0
    ) +
    scale_fill_gradient(
      low = fill_low,
      high = fill_high,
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
    labs(x = "Fold Enrichment") +
    coord_cartesian(clip = "off")

  if (is.null(x_breaks)) {
    max_fe <- ceiling(max(df$FoldEnrichment, na.rm = TRUE))
    x_breaks <- seq(0, max_fe, length.out = 2)
  }

  if (direction == "down") {
    p <- p +
      scale_x_continuous(
        breaks = -x_breaks,
        labels = x_breaks,
        expand = expansion(mult = c(0.02, 0.02)),
        limits = c(-axis_shrink * max_fe, 0)
      )
  } else {
    p <- p +
      scale_x_continuous(
        breaks = x_breaks,
        labels = x_breaks,
        expand = expansion(mult = c(0.02, 0.02)),
        limits = c(0, axis_shrink * max_fe)
      )
  }

  if (show_y_right) {
    p <- p + scale_y_discrete(position = "right")
  }

  p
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
