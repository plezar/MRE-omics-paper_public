library(tidyverse)
library(Matrix)

input_dir <- "data/raw/external/gbm_care_reference"
output_dir <- "data/intermediate/figure_3/gbm_care/IDH-WT"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

meta_data <- readRDS(file.path(input_dir, "meta_data_qc.RDS"))
meta_data <- meta_data[meta_data$Timepoint=="Primary",]
cell_type_anno <- readRDS(file.path(input_dir, "celltype_meta_data_2025_01_08.RDS"))
malignant_meta_data <- readRDS(file.path(input_dir, "malignant_meta_data_2025_01_08.RDS"))

rds_files <- list.files(input_dir)[grepl("\\umi_counts.RDS$", list.files(input_dir))]

# subset to ndGBM
rds_files <- rds_files[str_split(rds_files, "_", Inf, T)[,2] %in% meta_data$Sample]

sample_ids <- str_split_fixed(rds_files, "_", 4)[,2]
file_info <- tibble(file = rds_files, Sample = sample_ids)

count_list <- map(file_info$file, ~ readRDS(file.path(input_dir, .x)))
count_list <- map2(count_list, file_info$Sample, function(mat, sample_id) {Matrix(mat, sparse = TRUE)})

counts_combined <- do.call(cbind, count_list)
rm(count_list)
gc()

meta_data <- meta_data %>%
  rownames_to_column() %>%
  left_join(cell_type_anno %>% select(CellID, CellType), "CellID") %>%
  left_join(
    malignant_meta_data %>%
      select(CellID, State) %>%
      mutate(State = paste0(State, "-like")),
    "CellID"
  ) %>%
  drop_na(CellType) %>%
  column_to_rownames()

counts_combined <- counts_combined[,rownames(meta_data)]

stopifnot(colnames(counts_combined) == rownames(meta_data))

saveRDS(counts_combined, file.path(output_dir, "ndGBM_umi_counts.RDS"))
saveRDS(meta_data, file.path(output_dir, "ndGBM_meta_data.RDS"))
