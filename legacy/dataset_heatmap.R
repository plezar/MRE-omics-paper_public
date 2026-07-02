library(dplyr)
library(ggplot2)
library(patchwork)
library(readxl)
library(tibble)
library(tidyr)

source("utils.R")

normalize_patient_code <- function(x) {
  gsub("[.]", "-", x)
}

clean_annotation <- function(x, missing = "ND") {
  x <- trimws(as.character(x))
  x[x == ""] <- missing
  x[is.na(x)] <- missing
  x
}

count_present <- function(x) {
  if (is.numeric(x) || is.integer(x)) {
    sum(!is.na(x))
  } else {
    sum(!is.na(x) & trimws(as.character(x)) != "")
  }
}

make_palette <- function(values, palette_name, missing = "ND", missing_col = "#d9d9d9") {
  values <- clean_annotation(values, missing = missing)
  levels <- unique(values)
  non_missing <- setdiff(levels, missing)

  palette <- c()
  if (length(non_missing) > 0) {
    palette <- setNames(grDevices::hcl.colors(length(non_missing), palette_name), non_missing)
  }
  if (missing %in% levels) {
    palette <- c(palette, stats::setNames(missing_col, missing))
  }
  palette
}

abbreviate_annotation <- function(feature, value) {
  dplyr::case_when(
    value == "ND" ~ "ND",
    feature == "Type" & value == "anaplastic oligodendroglioma" ~ "AO",
    feature == "IDH" & value == "IDHmut" ~ "+",
    feature == "IDH" & value == "IDHwt" ~ "-",
    feature == "MGMT" & value == "methylated" ~ "+",
    feature == "MGMT" & value == "not methylated" ~ "",
    feature == "MGMT" & value == "test not performed" ~ "",
    value == "present" ~ "+",
    value == "not present" ~ "-",
    value == "test not performed" ~ "",
    TRUE ~ value
  )
}

roi_features <- c("ADC", "FA", "CBV", "CBF", "MTT", "K2", "VSI", "Gabs", "Gd", "Gl", "Y")
omics_features <- c("RNAseq", "Proteomic", "Lipidomic", "Metabolomic")
mre_profile_rows <- c("Soft-Elastic", "Stiff-Elastic", "Soft-Fluidic")
count_rows <- c(
  "Total ROIs",
  "RNA-seq", "Proteomics", "Lipidomics", "Metabolomics",
  "No label", "Necrosis", "Edema", "CE",
  mre_profile_rows
)
row_groups <- c(
  `Total ROIs` = "ROI coverage",
  `RNA-seq` = "Omics",
  Proteomics = "Omics",
  Lipidomics = "Omics",
  Metabolomics = "Omics",
  `No label` = "Segmentation",
  Necrosis = "Segmentation",
  Edema = "Segmentation",
  CE = "Segmentation",
  `Soft-Elastic` = "Abnormality",
  `Stiff-Elastic` = "Abnormality",
  `Soft-Fluidic` = "Abnormality"
)
annotation_rows <- c("IDH", "MGMT", "1p/10q", "TERT", "BRAF")
annotation_row_groups <- c(
  IDH = "Clinical data",
  MGMT = "Clinical data",
  `1p/10q` = "Clinical data",
  TERT = "Clinical data",
  BRAF = "Clinical data"
)

classify_molecular_status <- function(value) {
  value <- clean_annotation(value)

  dplyr::case_when(
    value %in% c("IDHmut", "methylated", "present") ~ "positive",
    value %in% c("IDHwt", "not methylated", "not present") ~ "negative",
    TRUE ~ "unknown"
  )
}

roi_data <- read_xlsx("Figure_2/data/Measurements_ROIs_2026_reprocOnc_nCET_normalize.xlsx") %>%
  mutate(PatientCode = normalize_patient_code(PatientCode))

analytes <- read.csv("Figure_1/data/ROIs_normalized_codes_Analytes.csv") %>%
  mutate(PatientCode = normalize_patient_code(PatientCode))

mre_clusters <- read.csv("Figure_1/results/MRE_clusters.csv") %>%
  transmute(
    PatientCode = normalize_patient_code(Patient.code),
    cluster_name = as.character(cluster_name)
  )

patient_meta <- read.csv("data/patient_meta.csv") %>%
  mutate(
    PatientCode = normalize_patient_code(PatientCode),
    across(-PatientCode, clean_annotation)
  ) %>%
  mutate(
    MGMT.status = if_else(grepl("%", MGMT.status), "methylated", MGMT.status)
  )

dataset <- full_join(
  roi_data %>% select(PatientCode, ROIs, segm, all_of(roi_features)),
  analytes %>% select(PatientCode, ROIs, all_of(omics_features)),
  by = c("PatientCode", "ROIs")
)

mre_cluster_summary <- mre_clusters %>%
  filter(cluster_name %in% mre_profile_rows) %>%
  count(PatientCode, cluster_name, name = "n_rois") %>%
  tidyr::pivot_wider(
    names_from = cluster_name,
    values_from = n_rois,
    values_fill = 0
  )

patient_summary <- dataset %>%
  group_by(PatientCode) %>%
  summarise(
    `Total ROIs` = n_distinct(ROIs),
    ADC = count_present(ADC),
    FA = count_present(FA),
    CBV = count_present(CBV),
    CBF = count_present(CBF),
    MTT = count_present(MTT),
    K2 = count_present(K2),
    VSI = count_present(VSI),
    Gabs = count_present(Gabs),
    Gd = count_present(Gd),
    Gl = count_present(Gl),
    Y = count_present(Y),
    `RNA-seq` = count_present(RNAseq),
    Proteomics = count_present(Proteomic),
    Lipidomics = count_present(Lipidomic),
    Metabolomics = count_present(Metabolomic),
    `No label` = sum(segm == 0, na.rm = TRUE),
    Necrosis = sum(segm == 1, na.rm = TRUE),
    Edema = sum(segm == 2, na.rm = TRUE),
    CE = sum(segm == 3, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(mre_cluster_summary, by = "PatientCode") %>%
  mutate(across(all_of(mre_profile_rows), ~ tidyr::replace_na(.x, 0))) %>%
  left_join(patient_meta, by = "PatientCode") %>%
  arrange(IDH.status, PatientCode)

patient_levels <- patient_summary$PatientCode

count_df <- patient_summary %>%
  select(PatientCode, all_of(count_rows)) %>%
  pivot_longer(-PatientCode, names_to = "feature", values_to = "count") %>%
  mutate(
    PatientCode = factor(PatientCode, levels = patient_levels),
    feature = factor(feature, levels = rev(count_rows)),
    group = factor(row_groups[as.character(feature)],
      levels = c("ROI coverage", "Omics", "Segmentation", "Abnormality")
    )
  )

annotation_df <- patient_summary %>%
  transmute(
    PatientCode,
    IDH = clean_annotation(IDH.status),
    MGMT = clean_annotation(MGMT.status),
    `1p/10q` = clean_annotation(X1p10q),
    TERT = clean_annotation(TERT),
    BRAF = clean_annotation(BRAF)
  ) %>%
  pivot_longer(-PatientCode, names_to = "feature", values_to = "value") %>%
  mutate(
    PatientCode = factor(PatientCode, levels = patient_levels),
    feature = factor(feature, levels = rev(annotation_rows)),
    group = factor(annotation_row_groups[as.character(feature)], levels = "Clinical data"),
    label = abbreviate_annotation(as.character(feature), value),
    fill_key = classify_molecular_status(value),
    label_color = if_else(fill_key == "positive", "white", "black")
  )

annotation_palette <- c(
  positive = "black",
  negative = "white",
  unknown = "#bdbdbd"
)

max_count <- max(count_df$count, na.rm = TRUE)

annotation_plot <- ggplot(annotation_df, aes(x = PatientCode, y = feature, fill = fill_key)) +
  geom_tile(color = "white", linewidth = 0.7) +
  geom_text(aes(label = label, color = label_color), size = 2.7, show.legend = FALSE) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  scale_fill_manual(values = annotation_palette, guide = "none") +
  scale_color_identity() +
  scale_y_discrete(position = "right") +
  labs(title = NULL, x = NULL, y = NULL) +
  theme_paper(10) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks = element_blank(),
    axis.text.y.left = element_blank(),
    axis.text.y.right = element_text(hjust = 0),
    strip.placement = "outside",
    strip.text.y.right = element_text(angle = 0, face = "bold"),
    plot.title = element_text(face = "bold", hjust = 0, margin = margin(b = 8)),
    plot.margin = margin(t = 5.5, r = 5.5, b = 0, l = 12)
  )

count_plot <- ggplot(count_df, aes(x = PatientCode, y = feature, fill = count)) +
  geom_tile(color = "white", linewidth = 0.7) +
  geom_text(
    aes(label = count, color = count >= max_count * 0.6),
    size = 2.8,
    show.legend = FALSE
  ) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradientn(
    colors = RColorBrewer::brewer.pal(9, "OrRd"),
    values = scales::rescale(c(0, ceiling(max_count / 2), max_count)),
    limits = c(0, max_count),
    name = "ROIs with data"
  ) +
  scale_color_manual(values = c(`TRUE` = "white", `FALSE` = "black")) +
  scale_y_discrete(position = "right") +
  labs(x = NULL, y = NULL) +
  theme_paper(10) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 8),
    axis.ticks = element_blank(),
    axis.text.y.left = element_blank(),
    axis.text.y.right = element_text(hjust = 0),
    strip.placement = "outside",
    strip.text.y.right = element_text(angle = 0, face = "bold"),
    legend.position = "right",
    plot.margin = margin(t = 0, r = 5.5, b = 5.5, l = 12)
  )

dir.create("Figure_1/figures", recursive = TRUE, showWarnings = FALSE)

combined_plot <- annotation_plot / count_plot +
  plot_layout(heights = c(length(annotation_rows), length(count_rows) * 1.1))

pdf("Figure_1/figures/dataset_heatmap.pdf", width = 5, height = 5)
print(combined_plot)
dev.off()
