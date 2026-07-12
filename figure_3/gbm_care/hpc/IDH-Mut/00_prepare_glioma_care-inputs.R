library(tidyverse)
library(Matrix)
library(Seurat)

input_dir <- "data/raw/external/idh_mut_gbm_care/GSE326221_RAW"
meta_dir <- "data/raw/external/idh_mut_gbm_care/meta_data"
output_dir <- "data/intermediate/figure_3/gbm_care/IDH-Mut"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

meta_data <- readRDS(file.path(meta_dir, "snrna_celltype_meta_data.RDS"))
malignant_meta_data <- readRDS(file.path(meta_dir, "snrna_malignant_meta_data.RDS"))
if (!"Timepoint" %in% colnames(meta_data) && "care_id" %in% colnames(meta_data)) {
  meta_data <- meta_data %>%
    mutate(
      Timepoint = case_when(
        str_detect(care_id, "T1$") ~ "Primary",
        str_detect(care_id, "T[23]$") ~ "Recurrent",
        TRUE ~ NA_character_
      )
    )
}
if ("Timepoint" %in% colnames(meta_data)) {
  meta_data <- meta_data[meta_data$Timepoint == "Primary", ]
}

malignant_state <- malignant_meta_data %>%
  transmute(
    CellID,
    State = if_else(str_detect(cell_state, "-like$"), cell_state, paste0(cell_state, "-like"))
  )
meta_data$State <- malignant_state$State[match(meta_data$CellID, malignant_state$CellID)]

meta_sample_ids <- unique(str_remove(rownames(meta_data), "-[^-]+-1$"))

mtx_files <- list.files(input_dir, pattern = "_matrix\\.mtx\\.gz$", full.names = FALSE)
mtx_file_info <- tibble(
  matrix = mtx_files,
  sample_id = str_match(mtx_files, "^GSM[0-9]+_(.*)_matrix\\.mtx\\.gz$")[, 2]
) %>%
  filter(sample_id %in% meta_sample_ids) %>%
  mutate(
    barcodes = str_replace(matrix, "_matrix\\.mtx\\.gz$", "_barcodes.tsv.gz"),
    features = str_replace(matrix, "_matrix\\.mtx\\.gz$", "_features.tsv.gz")
  )

h5_files <- list.files(input_dir, pattern = "_filtered_feature_bc_matrix\\.h5$", full.names = FALSE)
h5_file_info <- tibble(
  file = h5_files,
  sample_id = str_match(h5_files, "^GSM[0-9]+_(.*)_filtered_feature_bc_matrix\\.h5$")[, 2]
) %>%
  filter(sample_id %in% meta_sample_ids)

mtx_count_list <- pmap(
  mtx_file_info,
  function(matrix, sample_id, barcodes, features) {
    mat <- ReadMtx(
      mtx = file.path(input_dir, matrix),
      cells = file.path(input_dir, barcodes),
      features = file.path(input_dir, features),
      feature.column = 2,
      unique.features = TRUE
    )
    colnames(mat) <- paste(sample_id, colnames(mat), sep = "-")
    mat[, colnames(mat) %in% rownames(meta_data), drop = FALSE]
  }
)

h5_count_list <- map2(
  h5_file_info$file,
  h5_file_info$sample_id,
  function(file, sample_id) {
    mat <- Read10X_h5(file.path(input_dir, file), use.names = TRUE, unique.features = TRUE)
    if (is.list(mat)) {
      mat <- mat[["Gene Expression"]]
    }
    colnames(mat) <- paste(sample_id, colnames(mat), sep = "-")
    mat[, colnames(mat) %in% rownames(meta_data), drop = FALSE]
  }
)

count_list <- c(mtx_count_list, h5_count_list)
genes <- Reduce(intersect, map(count_list, rownames))
count_list <- map(count_list, ~ .x[genes, , drop = FALSE])

counts_combined <- do.call(cbind, count_list)
rm(count_list, mtx_count_list, h5_count_list)
gc()

meta_data <- meta_data[colnames(counts_combined), , drop = FALSE]

stopifnot(colnames(counts_combined) == rownames(meta_data))

saveRDS(counts_combined, file.path(output_dir, "ndGlioma_umi_counts.RDS"))
saveRDS(meta_data, file.path(output_dir, "ndGlioma_meta_data.RDS"))
