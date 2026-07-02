suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(patchwork)
})

source("src/plotting.R")

figure_dir <- "outputs/figures/figure_2"
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
labels <- yaml::read_yaml("src/labels.yaml")

normalize_patient_code <- function(x) {
  gsub("[.]", "-", x)
}

clean_annotation <- function(x, missing = "ND") {
  x <- trimws(as.character(x))
  x[x == "" | is.na(x)] <- missing
  x
}

abbreviate_annotation <- function(feature, value) {
  case_when(
    value == "ND" ~ "ND",
    feature == "IDH" & value == "IDHmut" ~ "+",
    feature == "IDH" & value == "IDHwt" ~ "-",
    feature == "MGMT" & value == "methylated" ~ "+",
    feature == "MGMT" & value != "methylated" ~ "-",
    value == "present" ~ "+",
    value == "not present" ~ "-",
    value == "test not performed" ~ "",
    TRUE ~ value
  )
}

classify_molecular_status <- function(value) {
  value <- clean_annotation(value)

  case_when(
    value %in% c("IDHmut", "methylated", "present") ~ "positive",
    value %in% c("IDHwt", "not methylated", "not present") ~ "negative",
    TRUE ~ "unknown"
  )
}

omics_features <- c("RNAseq", "Proteomic", "Lipidomic", "Metabolomic")
roi_rows <- c(
  "RNA-seq", "Proteomics", "Lipidomics", "Metabolomics",
  "Segmentation", "MRE profile"
)
row_groups <- c(
  `RNA-seq` = "Omics",
  Proteomics = "Omics",
  Lipidomics = "Omics",
  Metabolomics = "Omics",
  Segmentation = "ROI class",
  `MRE profile` = "ROI class"
)
annotation_rows <- c("IDH", "MGMT", "1p/10q", "TERT", "BRAF")

roi_data <- read_xlsx("data/raw/clinical/Measurements_ROIs_2026_reprocOnc_nCET_normalize.xlsx") %>%
  mutate(
    PatientCode = normalize_patient_code(PatientCode),
    ROIs = as.integer(ROIs),
    segmentation = recode(
      as.character(segm),
      `0` = "No label",
      `1` = "necrosis",
      `2` = "edema",
      `3` = "CET",
      .default = NA_character_
    )
  )

analytes <- read.csv("data/raw/clinical/roi_analyte_coverage.csv") %>%
  mutate(
    PatientCode = normalize_patient_code(PatientCode),
    ROIs = as.integer(ROIs)
  )

mre_clusters <- read.csv("outputs/results/figure_2/MRE_clusters.csv") %>%
  transmute(
    PatientCode = normalize_patient_code(Patient.code),
    ROIs = as.integer(ROI),
    `MRE profile` = as.character(cluster_name)
  )

patient_meta <- read.csv("data/raw/clinical/patient_metadata.csv") %>%
  mutate(
    PatientCode = normalize_patient_code(PatientCode),
    across(-PatientCode, clean_annotation),
    MGMT.status = if_else(grepl("%", MGMT.status), "methylated", MGMT.status)
  )

patient_levels <- patient_meta %>%
  semi_join(roi_data %>% distinct(PatientCode), by = "PatientCode") %>%
  arrange(IDH.status, PatientCode) %>%
  pull(PatientCode)
roi_levels <- as.character(1:7)

roi_grid <- expand_grid(
  PatientCode = patient_levels,
  ROIs = seq_len(7)
)

roi_dataset <- roi_grid %>%
  left_join(roi_data %>% select(PatientCode, ROIs, segmentation), by = c("PatientCode", "ROIs")) %>%
  left_join(analytes %>% select(PatientCode, ROIs, all_of(omics_features)), by = c("PatientCode", "ROIs")) %>%
  left_join(mre_clusters, by = c("PatientCode", "ROIs"))

omics_df <- roi_dataset %>%
  transmute(
    PatientCode,
    ROIs,
    `RNA-seq` = if_else(!is.na(RNAseq) & trimws(as.character(RNAseq)) != "", "Available/Present", NA_character_),
    Proteomics = if_else(!is.na(Proteomic) & trimws(as.character(Proteomic)) != "", "Available/Present", NA_character_),
    Lipidomics = if_else(!is.na(Lipidomic) & trimws(as.character(Lipidomic)) != "", "Available/Present", NA_character_),
    Metabolomics = if_else(!is.na(Metabolomic) & trimws(as.character(Metabolomic)) != "", "Available/Present", NA_character_)
  ) %>%
  pivot_longer(-c(PatientCode, ROIs), names_to = "feature", values_to = "class")

roi_class_df <- roi_dataset %>%
  transmute(
    PatientCode,
    ROIs,
    Segmentation = segmentation,
    `MRE profile`
  ) %>%
  pivot_longer(-c(PatientCode, ROIs), names_to = "feature", values_to = "class")

heatmap_df <- bind_rows(omics_df, roi_class_df) %>%
  mutate(
    PatientCode = factor(PatientCode, levels = patient_levels),
    ROIs = factor(ROIs, levels = roi_levels),
    feature = factor(feature, levels = rev(roi_rows)),
    group = factor(row_groups[as.character(feature)], levels = c("Omics", "ROI class")),
    class = replace_na(class, "Not assigned")
  )

annotation_df <- patient_meta %>%
  semi_join(roi_data %>% distinct(PatientCode), by = "PatientCode") %>%
  transmute(
    PatientCode,
    IDH = clean_annotation(IDH.status),
    MGMT = clean_annotation(MGMT.status),
    `1p/10q` = clean_annotation(X1p10q),
    TERT = clean_annotation(TERT),
    BRAF = clean_annotation(BRAF)
  ) %>%
  pivot_longer(all_of(annotation_rows), names_to = "feature", values_to = "value") %>%
  mutate(
    PatientCode = factor(PatientCode, levels = patient_levels),
    ROIs = 4,
    feature = factor(feature, levels = rev(annotation_rows)),
    group = "Clinical",
    label = abbreviate_annotation(as.character(feature), value),
    fill_key = classify_molecular_status(value),
    label_color = if_else(fill_key == "positive", "white", "black")
  )

annotation_palette <- c(
  positive = "#111111",
  negative = "#ffffff",
  unknown = "#d9d9d9"
)

class_palette <- c(
  `Not assigned` = "#e6e6e6",
  `Available/Present` = "#111111",
  `No label` = "#e6e6e6",
  label_palette("segmentation"),
  label_palette("profile")
)

annotation_plot <- ggplot(annotation_df, aes(x = ROIs, y = feature, fill = fill_key)) +
  geom_tile(width = 7, color = NA) +
  geom_text(aes(label = label, color = label_color), size = 2.1, show.legend = FALSE) +
  facet_grid(group ~ PatientCode) +
  scale_fill_manual(values = annotation_palette, guide = "none") +
  scale_color_identity() +
  scale_x_continuous(limits = c(0.5, 7.5), expand = c(0, 0)) +
  scale_y_discrete(position = "right") +
  labs(x = NULL, y = NULL) +
  theme_paper(8) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks = element_blank(),
    axis.text.y.left = element_blank(),
    axis.text.y.right = element_text(hjust = 0, size = 7.5),
    strip.placement = "outside",
    strip.text.x = element_text(face = "bold", margin = margin(t = 2, b = 2)),
    strip.text.y.right = element_text(angle = 0, face = "bold", size = 8),
    panel.spacing.x = unit(0.55, "mm"),
    plot.margin = margin(t = 5.5, r = 5.5, b = 2.5, l = 5.5)
  )

roi_plot <- ggplot(heatmap_df, aes(x = ROIs, y = feature, fill = class)) +
  geom_tile(color = "white", linewidth = 0.25) +
  facet_grid(group ~ PatientCode, scales = "free_y", space = "free_y", switch = "x") +
  scale_fill_manual(
    values = class_palette,
    breaks = c(
      "Available/Present", "No label", "necrosis", "edema", "CET",
      "Soft-Elastic", "Stiff-Elastic", "Soft-Fluidic", "Not assigned"
    ),
    name = NULL
  ) +
  scale_y_discrete(position = "right") +
  labs(x = NULL, y = NULL) +
  guides(fill = guide_legend(ncol = 2, override.aes = list(color = "white", linewidth = 0.25))) +
  theme_paper(8) +
  theme(
    panel.grid = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y.left = element_blank(),
    axis.text.y.right = element_text(hjust = 0, size = 7.5),
    strip.placement = "outside",
    strip.text.x = element_blank(),
    strip.text.y.right = element_text(angle = 0, face = "bold", size = 8),
    panel.spacing.x = unit(0.55, "mm"),
    legend.position = "bottom",
    legend.key.size = unit(3.2, "mm"),
    legend.text = element_text(size = 7),
    plot.margin = margin(t = 0, r = 5.5, b = 5.5, l = 5.5)
  )

combined_plot <- annotation_plot / roi_plot +
  plot_layout(heights = c(length(annotation_rows), length(roi_rows) * 1.15))

pdf(file.path(figure_dir, "dataset_heatmap.pdf"), width = 7.2, height = 2.8)
print(combined_plot)
dev.off()
