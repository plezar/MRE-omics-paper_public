# Load required libraries
library(dplyr)
library(tidyr)
library(ggplot2)
library(lme4)
library(emmeans)
library(broom.mixed)
library(patchwork)
library(rstatix)
library(ggpubr)

compute_facet_y_range <- function(data_summarised,
                                  stat_test_data,
                                  show_ns = FALSE,
                                  force_nonnegative = FALSE,
                                  use_absolute_y_padding = TRUE) {
  y_base <- data_summarised %>%
    group_by(IDH.status, name) %>%
    summarise(
      min_val = min(Mean - SE, na.rm = TRUE),
      max_val = max(Mean + SE, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      panel_range = max_val - min_val,
      panel_range = if_else(
        is.finite(panel_range) & panel_range > 0,
        panel_range,
        pmax(abs(max_val), 1, na.rm = TRUE)
      )
    )

  bracket_stats <- if (nrow(stat_test_data) > 0) {
    stat_test_data %>%
      mutate(display_bracket = show_ns | p.signif != "ns") %>%
      filter(display_bracket, is.finite(y.position)) %>%
      group_by(IDH.status, name) %>%
      summarise(
        bracket_top = {
          y_vals <- y.position[is.finite(y.position)]
          if (length(y_vals) == 0) NA_real_ else max(y_vals, na.rm = TRUE)
        },
        max_level = {
          lvl_vals <- level[is.finite(level)]
          if (length(lvl_vals) == 0) 1 else as.numeric(max(lvl_vals, na.rm = TRUE))
        },
        .groups = "drop"
      ) %>%
      filter(is.finite(bracket_top))
  } else {
    tibble(
      IDH.status = character(0),
      name = character(0),
      bracket_top = numeric(0),
      max_level = numeric(0)
    )
  }

  y_range <- y_base %>%
    left_join(bracket_stats, by = c("IDH.status", "name")) %>%
    mutate(
      y_min_padding = if (use_absolute_y_padding) pmax(0.08 * panel_range, 0.02) else 0.08 * panel_range,
      y_max_padding = if (use_absolute_y_padding) pmax(0.18 * panel_range, 0.05) else 0.18 * panel_range,
      bracket_padding = if (use_absolute_y_padding) {
        pmax((0.1 + 0.1 * coalesce(max_level, 1)) * panel_range, 0.015)
      } else {
        (0.1 + 0.1 * coalesce(max_level, 1)) * panel_range
      },
      y_min = min_val - y_min_padding,
      y_max_data = max_val + y_max_padding,
      y_max = if_else(
        is.na(bracket_top),
        y_max_data,
        pmax(y_max_data, bracket_top + bracket_padding)
      )
    ) %>%
    dplyr::select(IDH.status, name, y_min, y_max)

  if (force_nonnegative) {
    y_range <- y_range %>% mutate(y_min = pmax(y_min, 0))
  }

  y_range
}

assign_non_overlapping_levels <- function(x_start, x_end) {
  n <- length(x_start)
  if (n == 0) {
    return(integer(0))
  }

  ord <- order(x_start, x_end, na.last = TRUE)
  levels <- integer(n)
  lane_last_end <- numeric(0)

  for (i in ord) {
    placed <- FALSE
    if (length(lane_last_end) > 0) {
      for (lane in seq_along(lane_last_end)) {
        # Intervals sharing endpoints are treated as overlapping.
        if (x_start[i] > lane_last_end[lane]) {
          levels[i] <- lane
          lane_last_end[lane] <- x_end[i]
          placed <- TRUE
          break
        }
      }
    }
    if (!placed) {
      lane_last_end <- c(lane_last_end, x_end[i])
      levels[i] <- length(lane_last_end)
    }
  }

  levels
}

build_stat_test_positions <- function(stats_data,
                                      data_summarised,
                                      idh_status_filter,
                                      show_ns = FALSE,
                                      use_absolute_y_padding = TRUE,
                                      bracket_spacing_multiplier = 0.6) {
  if (nrow(stats_data) == 0) {
    return(
      tibble(
        IDH.status = character(0),
        name = character(0),
        .y. = character(0),
        group1 = character(0),
        group2 = character(0),
        p = numeric(0),
        p.adj = numeric(0),
        p.signif = character(0),
        p.adj.signif = character(0),
        y.position = numeric(0),
        level = integer(0)
      )
    )
  }

  cluster_levels <- levels(data_summarised$cluster_name)
  if (is.null(cluster_levels) || length(cluster_levels) == 0) {
    cluster_levels <- sort(unique(as.character(data_summarised$cluster_name)))
  }

  stats_data %>%
    mutate(
      .y. = "value",
      p = p.value,
      p.adj = p.value,
      p.signif = signif,
      p.adj.signif = signif
    ) %>%
    dplyr::select(IDH.status, name, .y., group1, group2, p, p.adj, p.signif, p.adj.signif) %>%
    left_join(
      data_summarised %>%
        filter(IDH.status == idh_status_filter) %>%
        group_by(name) %>%
        summarise(
          max_errorbar = max(Mean + SE, na.rm = TRUE),
          min_errorbar = min(Mean - SE, na.rm = TRUE),
          data_range = max_errorbar - min_errorbar,
          .groups = "drop"
        ),
      by = "name"
    ) %>%
    group_by(name) %>%
    group_modify(~ {
      df <- .x %>%
        mutate(
          display_bracket = show_ns | p.signif != "ns",
          x1 = match(as.character(group1), cluster_levels),
          x2 = match(as.character(group2), cluster_levels),
          x_start = pmin(x1, x2),
          x_end = pmax(x1, x2),
          panel_range = if_else(
            is.finite(data_range) & data_range > 0,
            data_range,
            pmax(abs(max_errorbar), abs(min_errorbar), 1, na.rm = TRUE)
          )
        )

      display_idx <- which(df$display_bracket & is.finite(df$x_start) & is.finite(df$x_end))
      df$level <- 1L
      if (length(display_idx) > 0) {
        df$level[display_idx] <- assign_non_overlapping_levels(
          x_start = df$x_start[display_idx],
          x_end = df$x_end[display_idx]
        )
      }

      df %>%
        mutate(
          base_offset = if (use_absolute_y_padding) pmax(bracket_spacing_multiplier * panel_range, 0.02) else bracket_spacing_multiplier * panel_range,
          step = if (use_absolute_y_padding) pmax(bracket_spacing_multiplier * panel_range, 0.02) else bracket_spacing_multiplier * panel_range,
          y.position = max_errorbar + base_offset + step * pmax(level - 1, 0)
        )
    }) %>%
    ungroup() %>%
    dplyr::select(-max_errorbar, -min_errorbar, -data_range,
           -display_bracket, -x1, -x2, -x_start, -x_end, -panel_range,
           -base_offset, -step)
}

add_stat_pvalue_layers <- function(plot_obj, stat_test_data, show_ns = FALSE) {
  stat_test_numeric <- stat_test_data %>%
    filter(grepl("^0\\.", p.signif))

  stat_test_asterisks <- stat_test_data %>%
    filter(grepl("^\\*+$", p.signif))

  plot_obj +
    stat_pvalue_manual(
      stat_test_numeric,
      label = "p.signif",
      tip.length = 0.02,
      step.increase = 0,
      hide.ns = !show_ns,
      size = 3,
      bracket.size = 0.6
    ) +
    stat_pvalue_manual(
      stat_test_asterisks,
      label = "p.signif",
      tip.length = 0.02,
      step.increase = 0,
      hide.ns = !show_ns,
      size = 6,
      bracket.size = 0.6
    )
}

create_faceted_cluster_plot <- function(data,
                                        data_summarised,
                                        stat_test_data,
                                        cluster_colors,
                                        y_scale = "free_y",
                                        show_ns = FALSE,
                                        use_absolute_y_padding = TRUE) {
  idh_levels <- unique(as.character(data_summarised$IDH.status))
  feature_levels <- unique(as.character(data_summarised$name))

  data <- data %>%
    mutate(
      IDH.status = factor(as.character(IDH.status), levels = idh_levels),
      name = factor(as.character(name), levels = feature_levels)
    )
  data_summarised <- data_summarised %>%
    mutate(
      IDH.status = factor(as.character(IDH.status), levels = idh_levels),
      name = factor(as.character(name), levels = feature_levels)
    )
  stat_test_data <- stat_test_data %>%
    mutate(
      IDH.status = factor(as.character(IDH.status), levels = idh_levels),
      name = factor(as.character(name), levels = feature_levels)
    )
  is_nonnegative_data <- all(data$value >= 0, na.rm = TRUE)

  y_range <- compute_facet_y_range(
    data_summarised = data_summarised,
    stat_test_data = stat_test_data,
    show_ns = show_ns,
    force_nonnegative = is_nonnegative_data,
    use_absolute_y_padding = use_absolute_y_padding
  ) %>%
    mutate(
      IDH.status = factor(as.character(IDH.status), levels = idh_levels),
      name = factor(as.character(name), levels = feature_levels)
    )

  p <- ggplot(data_summarised, aes(x = cluster_name, y = Mean, color = cluster_name)) +
    geom_line(
      data = data %>%
        group_by(Patient.Code, IDH.status, name) %>%
        mutate(n_clusters = n()) %>%
        filter(n_clusters > 1) %>%
        ungroup(),
      aes(x = cluster_name, y = value, group = Patient.Code),
      alpha = 0.2, color = "gray70", size = 0.5
    ) +
    geom_errorbar(
      aes(ymin = Mean - SE, ymax = Mean + SE, color = cluster_name),
      width = 0.2,
      position = position_dodge(0.3)
    ) +
    geom_point(
      data = data,
      aes(x = cluster_name, y = value, color = cluster_name),
      shape = 21,
      alpha = 0.4,
      size = 1,
      position = position_jitter(width = 0)
    ) +
    geom_point(
      aes(color = cluster_name),
      size = 3,
      position = position_dodge(0.3)
    ) +
    facet_wrap(
      vars(IDH.status, name),
      nrow = length(idh_levels),
      scales = y_scale
    ) +
    geom_blank(data = y_range, aes(x = 1, y = y_max), inherit.aes = FALSE) +
    geom_blank(data = y_range, aes(x = 1, y = y_min), inherit.aes = FALSE) +
    theme_paper(14) +
    labs(x = NULL, y = NULL) +
    theme(
      strip.background = element_rect(fill = "white", color = "white"),
      strip.text = element_text(face = "bold", size = 10),
      legend.position = "none",
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.margin = margin(t = 10, r = 10, b = 10, l = 10, unit = "pt")
    ) +
    scale_color_manual(values = cluster_colors, guide = "none")

  add_stat_pvalue_layers(p, stat_test_data = stat_test_data, show_ns = show_ns)
}

create_faceted_cluster_barplot <- function(data,
                                           data_summarised,
                                           stat_test_data,
                                           cluster_colors,
                                           y_scale = "free_y",
                                           show_ns = FALSE,
                                           use_absolute_y_padding = TRUE) {
  idh_levels <- unique(as.character(data_summarised$IDH.status))
  feature_levels <- unique(as.character(data_summarised$name))

  data <- data %>%
    mutate(
      IDH.status = factor(as.character(IDH.status), levels = idh_levels),
      name = factor(as.character(name), levels = feature_levels)
    )
  data_summarised <- data_summarised %>%
    mutate(
      IDH.status = factor(as.character(IDH.status), levels = idh_levels),
      name = factor(as.character(name), levels = feature_levels)
    )
  stat_test_data <- stat_test_data %>%
    mutate(
      IDH.status = factor(as.character(IDH.status), levels = idh_levels),
      name = factor(as.character(name), levels = feature_levels)
    )
  is_nonnegative_data <- all(data$value >= 0, na.rm = TRUE)

  y_range <- compute_facet_y_range(
    data_summarised = data_summarised,
    stat_test_data = stat_test_data,
    show_ns = show_ns,
    force_nonnegative = is_nonnegative_data,
    use_absolute_y_padding = use_absolute_y_padding
  ) %>%
    mutate(
      IDH.status = factor(as.character(IDH.status), levels = idh_levels),
      name = factor(as.character(name), levels = feature_levels)
    )

  p <- ggplot(data_summarised, aes(x = cluster_name, y = Mean, color = cluster_name, fill = cluster_name)) +
    geom_col(width = 0.7, alpha = 0.25, linewidth = 0.6, fill = NA) +
    geom_line(
      data = data %>%
        group_by(Patient.Code, IDH.status, name) %>%
        mutate(n_clusters = n()) %>%
        filter(n_clusters > 1) %>%
        ungroup(),
      aes(x = cluster_name, y = value, group = Patient.Code),
      alpha = 0.2, color = "gray70", size = 0.5,
      inherit.aes = FALSE
    ) +
    geom_errorbar(
      aes(ymin = Mean - SE, ymax = Mean + SE, color = cluster_name),
      width = 0.2
    ) +
    geom_point(
      data = data,
      aes(x = cluster_name, y = value, color = cluster_name),
      shape = 21,
      alpha = 0.4,
      size = 1,
      position = position_jitter(width = 0),
      inherit.aes = FALSE
    ) +
    facet_wrap(
      vars(IDH.status, name),
      nrow = length(idh_levels),
      scales = y_scale
    ) +
    geom_blank(data = y_range, aes(x = 1, y = y_max), inherit.aes = FALSE) +
    geom_blank(data = y_range, aes(x = 1, y = y_min), inherit.aes = FALSE) +
    theme_paper(14) +
    labs(x = NULL, y = NULL) +
    theme(
      strip.background = element_rect(fill = "white", color = "white"),
      strip.text = element_text(face = "bold", size = 10),
      legend.position = "none",
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.margin = margin(t = 10, r = 10, b = 10, l = 10, unit = "pt")
    ) +
    scale_color_manual(values = cluster_colors, guide = "none")# +
    #scale_fill_manual(values = cluster_colors, guide = "none")

  add_stat_pvalue_layers(p, stat_test_data = stat_test_data, show_ns = show_ns)
}

#' Analyze and visualize cluster comparisons across IDH subtypes
#'
#' @param data Data frame in long format with columns: Patient.Code, IDH.status, 
#'   cluster_name, name (feature), value
#' @param cluster_colors Named vector of colors for clusters (optional)
#' @param cluster_levels Character vector specifying cluster order (optional)
#' @param facet_ncol Number of columns for facet_wrap (default: 7)
#' @param adjust_method Method of p value adjustment (default: tukey)
#' @param show_ns Logical, whether to show non-significant comparisons (default: FALSE)
#' @param verbose Logical, whether to print detailed statistical output (default: TRUE)
#'
#' @return A list containing:
#'   - plot: Combined ggplot object
#'   - stats_within: Statistical results for within-IDH comparisons
#'   - stats_interaction: Statistical results for interaction effects
#'   - stat_test_list: List of stat.test tables for each IDH subtype
#'
#' @export
analyze_3_cluster_comparisons <- function(data,
                                        cluster_colors = NULL,
                                        cluster_levels = NULL,
                                        facet_ncol = 7,
                                        plot_ncol = 2,
                                        adjust_method = "tukey",
                                        y_scale = "free_y",
                                        show_ns = FALSE,
                                        verbose = TRUE,
                                        use_absolute_y_padding = TRUE,
                                        bracket_spacing_multiplier = 0.6) {
  
  # Validate input data
  required_cols <- c("Patient.Code", "IDH.status", "cluster_name", "name", "value")
  if (!all(required_cols %in% names(data))) {
    stop(paste("Data must contain columns:", paste(required_cols, collapse = ", ")))
  }
  
  # Get unique IDH statuses and clusters
  idh_statuses <- unique(data$IDH.status)
  if (length(idh_statuses) != 2) {
    stop("Data must contain exactly 2 IDH subtypes")
  }
  
  # Set cluster levels if not provided
  clusters <- sort(unique(as.character(data$cluster_name)))
  if (is.null(cluster_levels)) {
    cluster_levels <- clusters
  }
  data$cluster_name <- factor(data$cluster_name, levels = cluster_levels)
  
  # Set default colors if not provided
  if (is.null(cluster_colors)) {
    cluster_colors <- setNames(
      c("#E41A1C", "#377EB8", "#4DAF4A"),
      cluster_levels
    )
  }
  
  # Prepare summarized data
  data_summarised <- data %>%
    group_by(name, IDH.status, cluster_name) %>%
    summarise(Mean = mean(value, na.rm = TRUE), 
              SE = sd(value, na.rm = TRUE) / sqrt(n()), 
              .groups = "drop")
  
  # Statistical analysis - interaction model approach
  lm_stat_all <- data %>%
    group_by(name) %>%
    nest() %>%
    mutate(
      # Fit interaction model: cluster_name * IDH.status
      model = purrr::map(data, ~ {
        lmer(value ~ cluster_name * IDH.status + (1 | Patient.Code), data = .x)
      }),
      # Get emmeans for cluster comparisons within each IDH status
      emms_within_idh = purrr::map(model, ~ emmeans(.x, ~ cluster_name | IDH.status)),
      # Get emmeans for testing interaction
      emms_interaction = purrr::map(model, ~ emmeans(.x, ~ cluster_name * IDH.status)),
      # Pairwise comparisons within each IDH group
      contrasts_within = purrr::map(emms_within_idh, ~ as.data.frame(pairs(.x, adjust = adjust_method))),
      # Test if cluster effects differ between IDH groups
      contrasts_interaction = purrr::map(emms_interaction, function(emm) {
        tryCatch({
          # Create contrast list for all pairwise cluster comparisons
          # Format: (ClusterA - ClusterB in IDH1) - (ClusterA - ClusterB in IDH2)
          contrast_list <- list(
            "C1_vs_C2_IDH_diff" = c(1, -1, 0, -1, 1, 0),
            "C1_vs_C3_IDH_diff" = c(1, 0, -1, -1, 0, 1),
            "C2_vs_C3_IDH_diff" = c(0, 1, -1, 0, -1, 1)
          )
          as.data.frame(contrast(emm, contrast_list))
        }, error = function(e) {
          data.frame(contrast = character(0), estimate = numeric(0), 
                     SE = numeric(0), df = numeric(0), t.ratio = numeric(0), 
                     p.value = numeric(0))
        })
      })
    ) %>%
    dplyr::select(name, model, contrasts_within, contrasts_interaction)
  
  # Process within-IDH comparisons
  lm_stat_within <- lm_stat_all %>%
    dplyr::select(name, contrasts_within) %>%
    unnest(cols = c(contrasts_within)) %>%
    mutate(
      contrast = as.character(contrast),
      group1 = sub(" - .*", "", contrast),
      group2 = sub(".* - ", "", contrast),
      group1 = gsub("cluster_name", "", group1),
      group1 = gsub("\\)", "", group1),
      group1 = gsub("\\(", "", group1),
      group2 = gsub("\\)", "", group2),
      group2 = gsub("\\(", "", group2),
      group2 = gsub("cluster_name", "", group2),
      IDH.status = gsub("cluster_name|\\s+", "", IDH.status)
    ) %>%
    arrange(p.value) %>%
    mutate(signif = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      p.value < 0.1   ~ as.character(round(p.value, 3)),
      TRUE            ~ "ns"
    ))
  
  # Process interaction comparisons
  lm_stat_interaction <- lm_stat_all %>%
    dplyr::select(name, contrasts_interaction) %>%
    unnest(cols = c(contrasts_interaction)) %>%
    filter(n() > 0) %>%
    mutate(
      # Replace generic cluster names with actual cluster names
      contrast = case_when(
        grepl("C1_vs_C2", contrast) ~ paste0(cluster_levels[1], " vs ", cluster_levels[2], " (IDH difference)"),
        grepl("C1_vs_C3", contrast) ~ paste0(cluster_levels[1], " vs ", cluster_levels[3], " (IDH difference)"),
        grepl("C2_vs_C3", contrast) ~ paste0(cluster_levels[2], " vs ", cluster_levels[3], " (IDH difference)"),
        TRUE ~ contrast
      ),
      signif = case_when(
        p.value < 0.001 ~ "***",
        p.value < 0.01  ~ "**",
        p.value < 0.05  ~ "*",
        p.value < 0.1   ~ as.character(round(p.value, 3)),
        TRUE            ~ "ns"
      )
    )
  
  # Create stat.test table function
  create_stat_test <- function(idh_status_filter) {
    stats_data <- lm_stat_within %>% 
      filter(IDH.status == idh_status_filter)

    return(
      build_stat_test_positions(
        stats_data = stats_data,
        data_summarised = data_summarised,
        idh_status_filter = idh_status_filter,
        show_ns = show_ns,
        use_absolute_y_padding = use_absolute_y_padding,
        bracket_spacing_multiplier = bracket_spacing_multiplier
      )
    )
  }
  
  # Create stat.test tables for both IDH statuses
  stat_test_list <- setNames(
    lapply(idh_statuses, create_stat_test),
    idh_statuses
  )

  stat_test_data <- bind_rows(stat_test_list)

  # Build one faceted plot across IDH.status and feature name
  combined_plot <- create_faceted_cluster_plot(
    data = data,
    data_summarised = data_summarised,
    stat_test_data = stat_test_data,
    cluster_colors = cluster_colors,
    y_scale = y_scale,
    show_ns = show_ns,
    use_absolute_y_padding = use_absolute_y_padding
  )
  
  # Print verbose output if requested
  if (verbose) {
    cat("=== CLUSTER COMPARISON ANALYSIS RESULTS ===\n\n")
    cat("1. CLUSTER COMPARISONS WITHIN EACH IDH GROUP:\n\n")
    print(lm_stat_within %>% 
            arrange(IDH.status, name, p.value) %>%
            dplyr::select(IDH.status, name, group1, group2, estimate, p.value, signif))
    
    cat("\n2. INTERACTION TESTS:\n")
    cat("   (Test if cluster effects differ between IDH groups)\n\n")
    
    if (nrow(lm_stat_interaction) > 0) {
      print(lm_stat_interaction %>%
              arrange(name, p.value) %>%
              dplyr::select(name, contrast, estimate, p.value, signif))
    } else {
      cat("No interaction contrasts computed\n")
    }
  }
  
  # Return results
  return(list(
    plot = combined_plot,
    stats_within = lm_stat_within,
    stats_interaction = lm_stat_interaction,
    stat_test_list = stat_test_list,
    data_summarised = data_summarised
  ))
}

#' Analyze and visualize 3-cluster comparisons across IDH subtypes (barplot)
#'
#' Reuses the same statistical model and contrasts as `analyze_3_cluster_comparisons`,
#' but renders cluster means as bars (with error bars and individual sample points).
#'
#' @param data Data frame in long format with columns: Patient.Code, IDH.status,
#'   cluster_name, name (feature), value
#' @param cluster_colors Named vector of colors for clusters (optional)
#' @param cluster_levels Character vector specifying cluster order (optional)
#' @param facet_ncol Number of columns for facet_wrap (default: 7)
#' @param adjust_method Method of p value adjustment (default: tukey)
#' @param verbose Logical, whether to print detailed statistical output (default: TRUE)
#' @param use_absolute_y_padding Logical, whether to keep legacy absolute y-axis
#'   padding for statistical brackets (default: TRUE)
#' @param bracket_spacing_multiplier Numeric multiplier for vertical spacing
#'   between statistical brackets (default: 0.6)
#'
#' @return A list containing:
#'   - plot: Combined ggplot object (barplot rendering)
#'   - stats_within: Statistical results for within-IDH comparisons
#'   - stats_interaction: Statistical results for interaction effects
#'   - stat_test_list: List of stat.test tables for each IDH subtype
#'   - data_summarised: Mean/SE summary table used for plotting
#'
#' @export
analyze_3_cluster_comparisons_barplot <- function(data,
                                                  cluster_colors = NULL,
                                                  cluster_levels = NULL,
                                                  facet_ncol = 7,
                                                  plot_ncol = 2,
                                                  adjust_method = "tukey",
                                                  y_scale = "free_y",
                                                  show_ns = FALSE,
                                                  verbose = TRUE,
                                                  use_absolute_y_padding = TRUE,
                                                  bracket_spacing_multiplier = 0.6) {
  if (is.null(cluster_levels)) {
    cluster_levels <- sort(unique(as.character(data$cluster_name)))
  }
  data$cluster_name <- factor(as.character(data$cluster_name), levels = cluster_levels)

  if (is.null(cluster_colors)) {
    cluster_colors <- setNames(
      c("#E41A1C", "#377EB8", "#4DAF4A"),
      cluster_levels
    )
  }

  results <- analyze_3_cluster_comparisons(
    data = data,
    cluster_colors = cluster_colors,
    cluster_levels = cluster_levels,
    facet_ncol = facet_ncol,
    plot_ncol = plot_ncol,
    adjust_method = adjust_method,
    show_ns = show_ns,
    verbose = verbose,
    use_absolute_y_padding = use_absolute_y_padding,
    bracket_spacing_multiplier = bracket_spacing_multiplier
  )

  stat_test_data <- bind_rows(results$stat_test_list)
  results$plot <- create_faceted_cluster_barplot(
    data = data,
    data_summarised = results$data_summarised,
    stat_test_data = stat_test_data,
    cluster_colors = cluster_colors,
    y_scale = y_scale,
    show_ns = show_ns,
    use_absolute_y_padding = use_absolute_y_padding
  )

  results
}


#' Analyze and visualize 4-cluster comparisons across IDH subtypes
#'
#' Pairwise cluster contrasts are tested within each IDH group, and
#' interaction contrasts test whether each pairwise cluster difference differs
#' between IDH groups.
#'
#' @export
analyze_4_cluster_comparisons <- function(data,
                                          cluster_colors = NULL,
                                          cluster_levels = NULL,
                                          facet_ncol = 7,
                                          plot_ncol = 2,
                                          adjust_method = "tukey",
                                          show_ns = FALSE,
                                          verbose = TRUE) {

  required_cols <- c("Patient.Code", "IDH.status", "cluster_name", "name", "value")
  if (!all(required_cols %in% names(data))) {
    stop(paste("Data must contain columns:", paste(required_cols, collapse = ", ")))
  }

  idh_statuses <- unique(data$IDH.status)
  if (length(idh_statuses) != 2) {
    stop("Data must contain exactly 2 IDH subtypes")
  }

  clusters <- sort(unique(as.character(data$cluster_name)))
  if (is.null(cluster_levels)) {
    cluster_levels <- clusters
  }
  if (length(cluster_levels) != 4) {
    stop("analyze_4_cluster_comparisons requires exactly 4 cluster levels")
  }
  data$cluster_name <- factor(as.character(data$cluster_name), levels = cluster_levels)

  if (is.null(cluster_colors)) {
    cluster_colors <- setNames(
      c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3"),
      cluster_levels
    )
  }

  pair_idx <- t(combn(seq_along(cluster_levels), 2))
  pair_keys <- paste0("C", pair_idx[, 1], "_vs_C", pair_idx[, 2], "_IDH_diff")
  pair_labels <- paste0(
    cluster_levels[pair_idx[, 1]],
    " vs ",
    cluster_levels[pair_idx[, 2]],
    " (IDH difference)"
  )
  contrast_label_map <- setNames(pair_labels, pair_keys)

  build_interaction_contrasts <- function(n_levels) {
    contrasts <- vector("list", nrow(pair_idx))
    for (r in seq_len(nrow(pair_idx))) {
      i <- pair_idx[r, 1]
      j <- pair_idx[r, 2]
      v <- rep(0, n_levels * 2)
      v[i] <- 1
      v[j] <- -1
      v[n_levels + i] <- -1
      v[n_levels + j] <- 1
      contrasts[[r]] <- v
    }
    names(contrasts) <- pair_keys
    contrasts
  }

  data_summarised <- data %>%
    group_by(name, IDH.status, cluster_name) %>%
    summarise(
      Mean = mean(value, na.rm = TRUE),
      SE = sd(value, na.rm = TRUE) / sqrt(n()),
      .groups = "drop"
    )

  lm_stat_all <- data %>%
    group_by(name) %>%
    nest() %>%
    mutate(
      model = purrr::map(data, ~ {
        lmer(value ~ cluster_name * IDH.status + (1 | Patient.Code), data = .x)
      }),
      emms_within_idh = purrr::map(model, ~ emmeans(.x, ~ cluster_name | IDH.status)),
      emms_interaction = purrr::map(model, ~ emmeans(.x, ~ cluster_name * IDH.status)),
      contrasts_within = purrr::map(
        emms_within_idh,
        ~ as.data.frame(pairs(.x, adjust = adjust_method))
      ),
      contrasts_interaction = purrr::map(emms_interaction, function(emm) {
        tryCatch({
          as.data.frame(contrast(emm, build_interaction_contrasts(length(cluster_levels))))
        }, error = function(e) {
          data.frame(
            contrast = character(0),
            estimate = numeric(0),
            SE = numeric(0),
            df = numeric(0),
            t.ratio = numeric(0),
            p.value = numeric(0)
          )
        })
      })
    ) %>%
    dplyr::select(name, model, contrasts_within, contrasts_interaction)

  lm_stat_within <- lm_stat_all %>%
    dplyr::select(name, contrasts_within) %>%
    unnest(cols = c(contrasts_within)) %>%
    mutate(
      contrast = as.character(contrast),
      group1 = sub(" - .*", "", contrast),
      group2 = sub(".* - ", "", contrast),
      group1 = gsub("cluster_name", "", group1),
      group1 = gsub("\\)", "", group1),
      group1 = gsub("\\(", "", group1),
      group2 = gsub("\\)", "", group2),
      group2 = gsub("\\(", "", group2),
      group2 = gsub("cluster_name", "", group2),
      IDH.status = gsub("cluster_name|\\s+", "", IDH.status)
    ) %>%
    arrange(p.value) %>%
    mutate(signif = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      p.value < 0.1   ~ as.character(round(p.value, 3)),
      TRUE            ~ "ns"
    ))

  lm_stat_interaction <- lm_stat_all %>%
    dplyr::select(name, contrasts_interaction) %>%
    unnest(cols = c(contrasts_interaction)) %>%
    filter(n() > 0) %>%
    mutate(
      contrast = ifelse(
        contrast %in% names(contrast_label_map),
        contrast_label_map[contrast],
        contrast
      ),
      signif = case_when(
        p.value < 0.001 ~ "***",
        p.value < 0.01  ~ "**",
        p.value < 0.05  ~ "*",
        p.value < 0.1   ~ as.character(round(p.value, 3)),
        TRUE            ~ "ns"
      )
    )

  create_stat_test <- function(idh_status_filter) {
    stats_data <- lm_stat_within %>%
      filter(IDH.status == idh_status_filter)

    build_stat_test_positions(
      stats_data = stats_data,
      data_summarised = data_summarised,
      idh_status_filter = idh_status_filter,
      show_ns = show_ns
    )
  }

  stat_test_list <- setNames(
    lapply(idh_statuses, create_stat_test),
    idh_statuses
  )
  stat_test_data <- bind_rows(stat_test_list)

  combined_plot <- create_faceted_cluster_plot(
    data = data,
    data_summarised = data_summarised,
    stat_test_data = stat_test_data,
    cluster_colors = cluster_colors,
    show_ns = show_ns
  )

  if (verbose) {
    cat("=== 4-CLUSTER COMPARISON ANALYSIS RESULTS ===\n\n")
    cat("1. CLUSTER COMPARISONS WITHIN EACH IDH GROUP:\n\n")
    print(lm_stat_within %>%
            arrange(IDH.status, name, p.value) %>%
            dplyr::select(IDH.status, name, group1, group2, estimate, p.value, signif))

    cat("\n2. INTERACTION TESTS:\n")
    cat("   (Test if cluster effects differ between IDH groups)\n\n")
    if (nrow(lm_stat_interaction) > 0) {
      print(lm_stat_interaction %>%
              arrange(name, p.value) %>%
              dplyr::select(name, contrast, estimate, p.value, signif))
    } else {
      cat("No interaction contrasts computed\n")
    }
  }

  list(
    plot = combined_plot,
    stats_within = lm_stat_within,
    stats_interaction = lm_stat_interaction,
    stat_test_list = stat_test_list,
    data_summarised = data_summarised
  )
}


# Load required libraries
library(dplyr)
library(tidyr)
library(ggplot2)
library(lme4)
library(emmeans)
library(broom.mixed)
library(patchwork)
library(rstatix)
library(ggpubr)

#' Analyze and visualize cluster comparisons across IDH subtypes
#' Tests are performed vs 0 (within each IDH group; per cluster).
#'
#' Drop-in replacement for your original function, but with vs-0 tests.
#'
#' @export
analyze_3_cluster_comparisons_vs_0 <- function(data,
                                               cluster_colors = NULL,
                                               cluster_levels = NULL,
                                               facet_ncol = 7,
                                               plot_ncol = 2,
                                               adjust_method = "tukey",
                                               show_ns = FALSE,
                                               verbose = TRUE) {
  
  # Validate input data
  required_cols <- c("Patient.Code", "IDH.status", "cluster_name", "name", "value")
  if (!all(required_cols %in% names(data))) {
    stop(paste("Data must contain columns:", paste(required_cols, collapse = ", ")))
  }
  
  # Get unique IDH statuses
  idh_statuses <- unique(data$IDH.status)
  if (length(idh_statuses) != 2) {
    stop("Data must contain exactly 2 IDH subtypes")
  }
  
  # Set cluster levels if not provided
  if (is.null(cluster_levels)) {
    cluster_levels <- sort(unique(as.character(data$cluster_name)))
  }
  data$cluster_name <- factor(as.character(data$cluster_name), levels = cluster_levels)
  
  # Set default colors if not provided
  if (is.null(cluster_colors)) {
    base_cols <- c("#E41A1C", "#377EB8", "#4DAF4A")
    cluster_colors <- setNames(base_cols[seq_along(cluster_levels)], cluster_levels)
  }
  
  # Summarise data for plotting
  data_summarised <- data %>%
    group_by(name, IDH.status, cluster_name) %>%
    summarise(
      Mean = mean(value, na.rm = TRUE),
      SE   = sd(value, na.rm = TRUE) / sqrt(sum(!is.na(value))),
      .groups = "drop"
    )
  
  # Fit models per feature and compute EMM tests vs 0
  lm_stat_all <- data %>%
    group_by(name) %>%
    tidyr::nest() %>%
    mutate(
      model = purrr::map(data, ~ {
        lmer(value ~ cluster_name * IDH.status + (1 | Patient.Code), data = .x)
      }),
      emms_within_idh = purrr::map(model, ~ emmeans(.x, ~ cluster_name | IDH.status)),
      tests_within = purrr::map(emms_within_idh, ~ {
        as.data.frame(test(.x, null = 0, adjust = adjust_method))
      }),
      # interaction: IDH difference within each cluster (still "vs 0" because it's a difference)
      emms_idh_within_cluster = purrr::map(model, ~ emmeans(.x, ~ IDH.status | cluster_name)),
      tests_interaction = purrr::map(emms_idh_within_cluster, ~ {
        as.data.frame(pairs(.x, adjust = adjust_method))
      })
    ) %>%
    dplyr::select(name, model, tests_within, tests_interaction)
  
  # Process within-IDH tests (vs 0)
  lm_stat_within <- lm_stat_all %>%
    dplyr::select(name, tests_within) %>%
    unnest(cols = c(tests_within)) %>%
    {
      # emmeans::test() sometimes returns `emmean` instead of `estimate`
      if (!("estimate" %in% names(.)) && ("emmean" %in% names(.))) {
        . <- dplyr::rename(., estimate = emmean)
      }
      .
    } %>%
    mutate(
      group1 = as.character(cluster_name),
      group2 = as.character(cluster_name),
      signif = case_when(
        p.value < 0.001 ~ "***",
        p.value < 0.01  ~ "**",
        p.value < 0.05  ~ "*",
        p.value < 0.1   ~ as.character(round(p.value, 3)),
        TRUE            ~ "ns"
      )
    ) %>%
    arrange(p.value)
  
  # Process interaction tests (IDH differences within each cluster)
  lm_stat_interaction <- lm_stat_all %>%
    dplyr::select(name, tests_interaction) %>%
    unnest(cols = c(tests_interaction)) %>%
    mutate(
      contrast = paste0(as.character(cluster_name), ": ", contrast),
      signif = case_when(
        p.value < 0.001 ~ "***",
        p.value < 0.01  ~ "**",
        p.value < 0.05  ~ "*",
        p.value < 0.1   ~ as.character(round(p.value, 3)),
        TRUE            ~ "ns"
      )
    )
  
  # Create stat.test table function (for stat_pvalue_manual)
  create_stat_test <- function(idh_status_filter) {
    stats_data <- lm_stat_within %>%
      filter(IDH.status == idh_status_filter)

    build_stat_test_positions(
      stats_data = stats_data,
      data_summarised = data_summarised,
      idh_status_filter = idh_status_filter,
      show_ns = show_ns
    )
  }
  
  # Create stat.test tables for both IDH statuses
  stat_test_list <- setNames(
    lapply(idh_statuses, create_stat_test),
    idh_statuses
  )

  stat_test_data <- bind_rows(stat_test_list)

  combined_plot <- create_faceted_cluster_plot(
    data = data,
    data_summarised = data_summarised,
    stat_test_data = stat_test_data,
    cluster_colors = cluster_colors,
    show_ns = show_ns
  )
  
  if (verbose) {
    cat("=== CLUSTER COMPARISON ANALYSIS RESULTS ===\n\n")
    cat("1. WITHIN-IDH TESTS (each cluster mean vs 0):\n\n")
    print(lm_stat_within %>%
            arrange(IDH.status, name, p.value) %>%
            dplyr::select(IDH.status, name, cluster_name, estimate, p.value, signif))
    
    cat("\n2. INTERACTION TESTS:\n")
    cat("   (IDH difference within each cluster)\n\n")
    if (nrow(lm_stat_interaction) > 0) {
      print(lm_stat_interaction %>%
              arrange(name, p.value) %>%
              dplyr::select(name, contrast, estimate, p.value, signif))
    } else {
      cat("No interaction contrasts computed\n")
    }
  }
  
  list(
    plot = combined_plot,
    stats_within = lm_stat_within,
    stats_interaction = lm_stat_interaction,
    stat_test_list = stat_test_list,
    data_summarised = data_summarised
  )
}

analyze_2_cluster_comparisons <- function(data,
                                        cluster_colors = NULL,
                                        cluster_levels = NULL,
                                        facet_ncol = 7,
                                        plot_ncol = 2,
                                        adjust_method = "tukey",
                                        show_ns = FALSE,
                                        verbose = TRUE,
                                        y_scale = "free_y") {
  
  # Validate input data
  required_cols <- c("Patient.Code", "IDH.status", "cluster_name", "name", "value")
  if (!all(required_cols %in% names(data))) {
    stop(paste("Data must contain columns:", paste(required_cols, collapse = ", ")))
  }
  
  # Get unique IDH statuses and clusters
  idh_statuses <- unique(data$IDH.status)
  if (length(idh_statuses) != 2) {
    stop("Data must contain exactly 2 IDH subtypes")
  }
  
  clusters <- unique(data$cluster_name)
  if (length(clusters) != 2) {
    stop("Data must contain exactly 2 clusters")
  }
  
  # Set cluster levels if not provided
  if (is.null(cluster_levels)) {
    cluster_levels <- sort(as.character(clusters))
  }
  data$cluster_name <- factor(data$cluster_name, levels = cluster_levels)
  
  # Set default colors if not provided
  if (is.null(cluster_colors)) {
    cluster_colors <- setNames(
      c("#E41A1C", "#377EB8"),
      cluster_levels
    )
  }
  
  # Prepare summarized data
  data_summarised <- data %>%
    group_by(name, IDH.status, cluster_name) %>%
    summarise(Mean = mean(value, na.rm = TRUE), 
              SE = sd(value, na.rm = TRUE) / sqrt(n()), 
              .groups = "drop")
  
  # Statistical analysis - interaction model approach
  lm_stat_all <- data %>%
    group_by(name) %>%
    nest() %>%
    mutate(
      # Fit interaction model: cluster_name * IDH.status
      model = purrr::map(data, ~ {
        lmer(value ~ cluster_name * IDH.status + (1 | Patient.Code), data = .x)
      }),
      # Get emmeans for cluster comparisons within each IDH status
      emms_within_idh = purrr::map(model, ~ emmeans(.x, ~ cluster_name | IDH.status)),
      # Get emmeans for testing interaction
      emms_interaction = purrr::map(model, ~ emmeans(.x, ~ cluster_name * IDH.status)),
      # Pairwise comparisons within each IDH group
      contrasts_within = purrr::map(emms_within_idh, ~ as.data.frame(pairs(.x, adjust = adjust_method))),
      # Test if cluster effects differ between IDH groups
      contrasts_interaction = purrr::map(emms_interaction, function(emm) {
        tryCatch({
          # For 2 clusters and 2 IDH groups, emmeans grid has 4 rows:
          # (C1, IDH1), (C2, IDH1), (C1, IDH2), (C2, IDH2)
          # Contrast: (C1-C2 in IDH1) - (C1-C2 in IDH2)
          contrast_list <- list(
            "C1_vs_C2_IDH_diff" = c(1, -1, -1, 1)
          )
          as.data.frame(contrast(emm, contrast_list))
        }, error = function(e) {
          data.frame(contrast = character(0), estimate = numeric(0), 
                     SE = numeric(0), df = numeric(0), t.ratio = numeric(0), 
                     p.value = numeric(0))
        })
      })
    ) %>%
    dplyr::select(name, model, contrasts_within, contrasts_interaction)
  
  # Process within-IDH comparisons
  lm_stat_within <- lm_stat_all %>%
    dplyr::select(name, contrasts_within) %>%
    unnest(cols = c(contrasts_within)) %>%
    mutate(
      contrast = as.character(contrast),
      group1 = sub(" - .*", "", contrast),
      group2 = sub(".* - ", "", contrast),
      group1 = gsub("cluster_name", "", group1),
      group1 = gsub("\\)", "", group1),
      group1 = gsub("\\(", "", group1),
      group2 = gsub("\\)", "", group2),
      group2 = gsub("\\(", "", group2),
      group2 = gsub("cluster_name", "", group2),
      IDH.status = gsub("cluster_name|\\s+", "", IDH.status)
    ) %>%
    arrange(p.value) %>%
    mutate(signif = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      p.value < 0.1   ~ as.character(round(p.value, 3)),
      TRUE            ~ "ns"
    ))
  
  # Process interaction comparisons
  lm_stat_interaction <- lm_stat_all %>%
    dplyr::select(name, contrasts_interaction) %>%
    unnest(cols = c(contrasts_interaction)) %>%
    filter(n() > 0) %>%
    mutate(
      contrast = case_when(
        grepl("C1_vs_C2", contrast) ~ paste0(cluster_levels[1], " vs ", cluster_levels[2], " (IDH difference)"),
        TRUE ~ contrast
      ),
      signif = case_when(
        p.value < 0.001 ~ "***",
        p.value < 0.01  ~ "**",
        p.value < 0.05  ~ "*",
        p.value < 0.1   ~ as.character(round(p.value, 3)),
        TRUE            ~ "ns"
      )
    )
  
  # Create stat.test table function
  create_stat_test <- function(idh_status_filter) {
    stats_data <- lm_stat_within %>% 
      filter(IDH.status == idh_status_filter)

    return(
      build_stat_test_positions(
        stats_data = stats_data,
        data_summarised = data_summarised,
        idh_status_filter = idh_status_filter,
        show_ns = show_ns
      )
    )
  }
  
  # Create stat.test tables for both IDH statuses
  stat_test_list <- setNames(
    lapply(idh_statuses, create_stat_test),
    idh_statuses
  )

  stat_test_data <- bind_rows(stat_test_list)

  combined_plot <- create_faceted_cluster_plot(
    data = data,
    data_summarised = data_summarised,
    stat_test_data = stat_test_data,
    cluster_colors = cluster_colors,
    show_ns = show_ns,
    y_scale = y_scale
  )
  
  # Print verbose output if requested
  if (verbose) {
    cat("=== CLUSTER COMPARISON ANALYSIS RESULTS ===\n\n")
    cat("1. CLUSTER COMPARISONS WITHIN EACH IDH GROUP:\n\n")
    print(lm_stat_within %>% 
            arrange(IDH.status, name, p.value) %>%
            dplyr::select(IDH.status, name, group1, group2, estimate, p.value, signif))
    
    cat("\n2. INTERACTION TESTS:\n")
    cat("   (Test if cluster effects differ between IDH groups)\n\n")
    
    if (nrow(lm_stat_interaction) > 0) {
      print(lm_stat_interaction %>%
              arrange(name, p.value) %>%
              dplyr::select(name, contrast, estimate, p.value, signif))
    } else {
      cat("No interaction contrasts computed\n")
    }
  }
  
  # Return results
  return(list(
    plot = combined_plot,
    stats_within = lm_stat_within,
    stats_interaction = lm_stat_interaction,
    stat_test_list = stat_test_list,
    data_summarised = data_summarised
  ))
}

#' Analyze and visualize cluster comparisons without IDH interaction
#'
#' Fits a mixed model per feature without interaction terms:
#' `value ~ cluster_name + (1 | Patient.Code)`.
#' Pairwise cluster contrasts are computed across all samples.
#'
#' @param data Data frame in long format with columns: Patient.Code, IDH.status,
#'   cluster_name, name (feature), value
#' @param cluster_colors Named vector of colors for clusters (optional)
#' @param cluster_levels Character vector specifying cluster order (optional)
#' @param facet_ncol Number of columns for facet_wrap (default: 7)
#' @param plot_ncol Retained for compatibility (default: 2)
#' @param adjust_method Method of p value adjustment (default: tukey)
#' @param y_scale Y scale mode for facets (default: "free_y")
#' @param show_ns Logical, whether to show non-significant comparisons (default: FALSE)
#' @param verbose Logical, whether to print detailed statistical output (default: TRUE)
#'
#' @return A list containing:
#'   - plot: Combined ggplot object
#'   - stats_within: Statistical results for pairwise cluster comparisons
#'   - stat_test: Table used by stat_pvalue_manual
#'   - data_summarised: Mean/SE summary table used for plotting
#'
#' @export
analyze_cluster_comparisons_no_int <- function(data,
                                               cluster_colors = NULL,
                                               cluster_levels = NULL,
                                               facet_ncol = 7,
                                               plot_ncol = 2,
                                               adjust_method = "tukey",
                                               y_scale = "free_y",
                                               show_ns = FALSE,
                                               verbose = TRUE) {

  required_cols <- c("Patient.Code", "IDH.status", "cluster_name", "name", "value")
  if (!all(required_cols %in% names(data))) {
    stop(paste("Data must contain columns:", paste(required_cols, collapse = ", ")))
  }

  if (is.null(cluster_levels)) {
    cluster_levels <- sort(unique(as.character(data$cluster_name)))
  }
  if (length(cluster_levels) < 2) {
    stop("At least 2 cluster levels are required")
  }
  data$cluster_name <- factor(as.character(data$cluster_name), levels = cluster_levels)

  if (is.null(cluster_colors)) {
    base_cols <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3")
    cluster_colors <- setNames(base_cols[seq_along(cluster_levels)], cluster_levels)
  }

  data_summarised <- data %>%
    group_by(name, cluster_name) %>%
    summarise(
      Mean = mean(value, na.rm = TRUE),
      SE = sd(value, na.rm = TRUE) / sqrt(sum(!is.na(value))),
      .groups = "drop"
    )

  lm_stat_all <- data %>%
    group_by(name) %>%
    nest() %>%
    mutate(
      model = purrr::map(data, ~ {
        lmer(value ~ cluster_name + (1 | Patient.Code), data = .x)
      }),
      emms_within = purrr::map(model, ~ emmeans(.x, ~ cluster_name)),
      contrasts_within = purrr::map(emms_within, ~ as.data.frame(pairs(.x, adjust = adjust_method)))
    ) %>%
    dplyr::select(name, model, contrasts_within)

  lm_stat_within <- lm_stat_all %>%
    dplyr::select(name, contrasts_within) %>%
    unnest(cols = c(contrasts_within)) %>%
    mutate(
      contrast = as.character(contrast),
      group1 = sub(" - .*", "", contrast),
      group2 = sub(".* - ", "", contrast),
      group1 = trimws(gsub("cluster_name|\\(|\\)", "", group1)),
      group2 = trimws(gsub("cluster_name|\\(|\\)", "", group2))
    ) %>%
    arrange(p.value) %>%
    mutate(
      signif = case_when(
        p.value < 0.001 ~ "***",
        p.value < 0.01  ~ "**",
        p.value < 0.05  ~ "*",
        p.value < 0.1   ~ as.character(round(p.value, 3)),
        TRUE            ~ "ns"
      )
    )

  data_summarised_with_idh <- data_summarised %>%
    mutate(IDH.status = "All")

  stats_with_idh <- lm_stat_within %>%
    mutate(IDH.status = "All")

  stat_test <- build_stat_test_positions(
    stats_data = stats_with_idh,
    data_summarised = data_summarised_with_idh,
    idh_status_filter = "All",
    show_ns = show_ns
  ) %>%
    dplyr::select(-IDH.status)

  is_nonnegative_data <- all(data$value >= 0, na.rm = TRUE)
  y_range <- compute_facet_y_range(
    data_summarised = data_summarised_with_idh,
    stat_test_data = stat_test %>% mutate(IDH.status = "All"),
    show_ns = show_ns,
    force_nonnegative = is_nonnegative_data
  ) %>%
    dplyr::select(name, y_min, y_max)

  p <- ggplot(data_summarised, aes(x = cluster_name, y = Mean, color = cluster_name)) +
    geom_line(
      data = data %>%
        group_by(Patient.Code, name) %>%
        mutate(n_clusters = n()) %>%
        filter(n_clusters > 1) %>%
        ungroup(),
      aes(x = cluster_name, y = value, group = Patient.Code),
      alpha = 0.2, color = "gray70", linewidth = 0.5
    ) +
    geom_errorbar(
      aes(ymin = Mean - SE, ymax = Mean + SE, color = cluster_name),
      width = 0.2,
      position = position_dodge(0.3)
    ) +
    geom_point(
      data = data,
      aes(x = cluster_name, y = value, color = cluster_name),
      shape = 21,
      alpha = 0.4,
      size = 1,
      position = position_jitter(width = 0)
    ) +
    geom_point(
      aes(color = cluster_name),
      size = 3,
      position = position_dodge(0.3)
    ) +
    facet_wrap(
      vars(name),
      ncol = facet_ncol,
      scales = y_scale
    ) +
    geom_blank(data = y_range, aes(x = 1, y = y_max), inherit.aes = FALSE) +
    geom_blank(data = y_range, aes(x = 1, y = y_min), inherit.aes = FALSE) +
    theme_paper(14) +
    labs(x = NULL, y = NULL) +
    theme(
      strip.background = element_rect(fill = "white", color = "white"),
      strip.text = element_text(face = "bold", size = 10),
      legend.position = "none",
      axis.text.x = element_text(angle = 45, hjust = 1),
      plot.margin = margin(t = 10, r = 10, b = 10, l = 10, unit = "pt")
    ) +
    scale_color_manual(values = cluster_colors, guide = "none")

  p <- add_stat_pvalue_layers(p, stat_test_data = stat_test, show_ns = show_ns)

  if (plot_ncol == 1) {
    p <- p + theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.x = element_blank()
    )
  }

  if (verbose) {
    cat("=== CLUSTER COMPARISON ANALYSIS RESULTS (NO INTERACTION) ===\n\n")
    cat("1. POOLED CLUSTER COMPARISONS:\n\n")
    print(lm_stat_within %>%
            arrange(name, p.value) %>%
            dplyr::select(name, group1, group2, estimate, p.value, signif))
  }

  list(
    plot = p,
    stats_within = lm_stat_within,
    stat_test = stat_test,
    data_summarised = data_summarised
  )
}

#' Backward-compatible alias for no-interaction cluster comparisons.
#'
#' @export
analyze_cluster_comparisons <- function(...) {
  analyze_cluster_comparisons_no_int(...)
}
