theme_paper <- function(font_size) {
  cowplot::theme_cowplot(font_size) +
    ggplot2::theme(
      axis.line = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.75),
      strip.background = ggplot2::element_rect(fill = "white", color = "white"),
      strip.text = ggplot2::element_text(face = "bold", size = 10)
    )
}



# Color palettes
palette_mre_profile <- c(
  "Soft-Elastic" = "#B8860B",
  "Soft-Fluidic" = "#4682B4",
  "Stiff-Elastic" = "#B22222",
  "Stiff-Fluidic" = "#2E8B57"
)

palette_lipid_cluster <- c(
  "1" = "#E8B4D4",
  "2" = "#A8D5E2",
  "3" = "#F4D89F",
  "4" = "#C5E1A5"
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

palette_anatomical_region <- c(
  "necrosis" = "#351f5a",
  "edema" = "#5E60CE",
  "CET" = "#C05299"
)

palette_net <- c(
  "Other" = "#9AA0A6",
  "Edema" = "#2F9EAA",
  "NET" = "#8C6AD9"
)

palette_idh <- c(
  "IDHmut" = "#808080",
  "IDHwt" = "#000000"
)

vessel_palette <- c(
  "Art" = "#4E79A7",
  "Art+" = "#76B7B2",
  "AV" = "#59A14F",
  "Ven+" = "#F28E2B",
  "Ven" = "#E15759"
)

habitat_palette <- c(
  "HAT" = "#1B9E77",
  "LAT" = "#D95F02",
  "IPE" = "#7570B3",
  "VPE" = "#E7298A",
  "EHV" = "#66A61E",
  "NA" = "#A6761D",
  "HTS7" = "#666666"
)

palette_mofa_clusters <- c(
  "1" = "#B03A2E",  # deep red (distinct)
  "2" = "#2874A6",  # medium blue
  "3" = "darkgrey"   # slightly lighter blue
)

palette_idh_colorful <- c(
  "IDHmut" = "#C73E1D",  # Deep brick red
  "IDHwt" = "#2E8B8B"    # Dark teal/sage
)
