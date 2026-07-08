library(readxl)

aligned_input <- "outputs/data/figure_5/SD2A_human_intensities_aligned.csv"
local_input <- "data/raw/lipidomics/Lipids_Normalized.csv"
sample_sheet_input <- "data/raw/lipidomics/osetrova_integration/41467_2024_48734_MOESM5_ESM.xlsx"
region_mapping_input <- "data/raw/lipidomics/osetrova_integration/SD2B_region_coarse_mapping.csv"
region_blacklist_input <- "data/raw/lipidomics/osetrova_integration/region_blacklist.txt"

normal_profiles_output <- "outputs/data/figure_5/SD2A_normal_profiles_median.csv"
abnormality_output <- "outputs/results/figure_5/lipidomic_abnormality_spearman.csv"

dir.create(dirname(normal_profiles_output), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(abnormality_output), recursive = TRUE, showWarnings = FALSE)

normalize_text <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  gsub("[[:space:]]+", " ", x)
}

aligned_sd2a <- read.csv(aligned_input, check.names = FALSE)
aligned_features <- normalize_text(aligned_sd2a[[1]])
aligned_sd2a[[1]] <- aligned_features
aligned_sd2a[-1] <- lapply(aligned_sd2a[-1], as.numeric)

local_lipids <- read.csv(local_input, check.names = FALSE)
local_features <- normalize_text(local_lipids[[1]])
local_lipids[[1]] <- local_features
local_lipids <- local_lipids[local_lipids[[1]] != "Total_protein (µg)", , drop = FALSE]
local_lipids[-1] <- lapply(local_lipids[-1], as.numeric)

sd2b_samples <- read_excel(
  sample_sheet_input,
  sheet = "SD2Bhuman_samples",
  skip = 3,
  .name_repair = "minimal"
)
sd2b_samples <- as.data.frame(sd2b_samples, check.names = FALSE)
colnames(sd2b_samples) <- trimws(colnames(sd2b_samples))
sd2b_samples$`HRMS Sample ID` <- normalize_text(sd2b_samples$`HRMS Sample ID`)
sd2b_samples$`Region Full Name` <- normalize_text(sd2b_samples$`Region Full Name`)

region_mapping <- read.csv(region_mapping_input, check.names = FALSE)
region_mapping$`Region Full Name` <- normalize_text(region_mapping$`Region Full Name`)
region_mapping$coarse_region_5class <- normalize_text(region_mapping$coarse_region_5class)

region_blacklist <- readLines(region_blacklist_input, warn = FALSE)
region_blacklist <- normalize_text(region_blacklist)
region_blacklist <- region_blacklist[region_blacklist != ""]

sd2b_samples <- merge(
  sd2b_samples,
  region_mapping[, c("Region Full Name", "coarse_region_5class"), drop = FALSE],
  by = "Region Full Name",
  all.x = TRUE,
  sort = FALSE
)

sd2b_samples <- sd2b_samples[
  !sd2b_samples$`Region Full Name` %in% region_blacklist,
  ,
  drop = FALSE
]
sd2b_samples <- sd2b_samples[!is.na(sd2b_samples$coarse_region_5class), , drop = FALSE]

sd2a_sample_ids <- colnames(aligned_sd2a)[-1]
kept_sd2a_samples <- sd2b_samples$`HRMS Sample ID`
kept_sd2a_samples <- kept_sd2a_samples[kept_sd2a_samples %in% sd2a_sample_ids]

sd2b_samples <- sd2b_samples[match(kept_sd2a_samples, sd2b_samples$`HRMS Sample ID`), , drop = FALSE]
aligned_sd2a <- aligned_sd2a[, c(colnames(aligned_sd2a)[1], kept_sd2a_samples), drop = FALSE]

coarse_regions <- unique(sd2b_samples$coarse_region_5class)
normal_profiles <- data.frame(Feature = aligned_sd2a[[1]], check.names = FALSE)

for (coarse_region in coarse_regions) {
  region_samples <- sd2b_samples$`HRMS Sample ID`[sd2b_samples$coarse_region_5class == coarse_region]
  region_matrix <- as.matrix(aligned_sd2a[, region_samples, drop = FALSE])
  normal_profiles[[coarse_region]] <- apply(region_matrix, 1, median, na.rm = TRUE)
}

write.csv(normal_profiles, normal_profiles_output, row.names = FALSE, quote = FALSE)

local_lipids <- local_lipids[match(normal_profiles$Feature, local_lipids[[1]]), , drop = FALSE]
local_matrix <- as.matrix(local_lipids[, -1, drop = FALSE])
rownames(local_matrix) <- local_lipids[[1]]

normal_matrix <- as.matrix(normal_profiles[, -1, drop = FALSE])
rownames(normal_matrix) <- normal_profiles$Feature

sample_correlations <- cor(
  local_matrix,
  normal_matrix,
  method = "spearman",
  use = "pairwise.complete.obs"
)

sample_abnormality <- 1 - sample_correlations
sample_abnormality <- as.data.frame(sample_abnormality, check.names = FALSE)
sample_abnormality$Sample <- rownames(sample_abnormality)
sample_abnormality <- sample_abnormality[, c("Sample", coarse_regions), drop = FALSE]

write.csv(sample_abnormality, abnormality_output, row.names = FALSE, quote = FALSE)

cat("Wrote normal profiles:", normal_profiles_output, "\n")
cat("Wrote abnormality matrix:", abnormality_output, "\n")
cat("Aligned lipids used:", nrow(normal_profiles), "\n")
cat("Reference samples used:", nrow(sd2b_samples), "\n")
cat("Reference coarse regions:", length(coarse_regions), "\n")
cat("Tumor samples scored:", nrow(sample_abnormality), "\n")
