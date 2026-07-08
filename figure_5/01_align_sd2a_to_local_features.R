library(readxl)

input_xlsx <- "data/raw/lipidomics/osetrova_integration/41467_2024_48734_MOESM5_ESM.xlsx"
input_local <- "data/raw/lipidomics/Lipids_Normalized.csv"

output_dir <- "outputs/data/figure_5"
output_matrix <- file.path(output_dir, "SD2A_human_intensities_aligned.csv")
output_mapping <- file.path(output_dir, "SD2A_human_feature_mapping.csv")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

normalize_feature <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  gsub("\\s+", " ", x)
}

local_data <- read.csv(input_local, check.names = FALSE)
local_features <- normalize_feature(local_data[[1]])
local_features <- local_features[local_features != ""]
local_features <- local_features[local_features != "Total_protein (µg)"]
local_features <- unique(local_features)

sd2a_lipids <- read_excel(
  input_xlsx,
  sheet = "SD2Ahuman_lipids",
  skip = 3,
  .name_repair = "minimal"
)
sd2a_lipids <- as.data.frame(sd2a_lipids, check.names = FALSE)
colnames(sd2a_lipids) <- trimws(colnames(sd2a_lipids))

sd2a_lipids <- sd2a_lipids[, c("Peak ID", "Lipid Class", "Lipid Category", "Lipid Species"), drop = FALSE]
sd2a_lipids$`Peak ID` <- normalize_feature(sd2a_lipids$`Peak ID`)
sd2a_lipids$`Lipid Class` <- normalize_feature(sd2a_lipids$`Lipid Class`)
sd2a_lipids$`Lipid Category` <- normalize_feature(sd2a_lipids$`Lipid Category`)
sd2a_lipids$`Lipid Species` <- normalize_feature(sd2a_lipids$`Lipid Species`)
sd2a_lipids <- sd2a_lipids[sd2a_lipids$`Lipid Species` != "", , drop = FALSE]

sd2a_intensity <- read_excel(
  input_xlsx,
  sheet = "SD2Chuman_intensities",
  skip = 4,
  .name_repair = "minimal"
)
sd2a_intensity <- as.data.frame(sd2a_intensity, check.names = FALSE)
colnames(sd2a_intensity) <- trimws(colnames(sd2a_intensity))
colnames(sd2a_intensity)[1] <- "Peak ID"
sd2a_intensity$`Peak ID` <- normalize_feature(sd2a_intensity$`Peak ID`)
sd2a_intensity[-1] <- lapply(sd2a_intensity[-1], as.numeric)

sd2a_lipids <- sd2a_lipids[sd2a_lipids$`Peak ID` %in% sd2a_intensity$`Peak ID`, , drop = FALSE]
sd2a_intensity <- sd2a_intensity[match(sd2a_lipids$`Peak ID`, sd2a_intensity$`Peak ID`), , drop = FALSE]

mapping_rows <- vector("list", length(local_features))

for (i in seq_along(local_features)) {
  local_feature <- local_features[[i]]
  candidate_rows <- sd2a_lipids[0, c("Peak ID", "Lipid Class", "Lipid Category", "Lipid Species"), drop = FALSE]
  match_rule <- NA_character_

  exact_rows <- sd2a_lipids[
    sd2a_lipids$`Lipid Species` == local_feature,
    c("Peak ID", "Lipid Class", "Lipid Category", "Lipid Species"),
    drop = FALSE
  ]
  if (nrow(exact_rows) > 0) {
    candidate_rows <- exact_rows
    match_rule <- "exact"
  }

  if (nrow(candidate_rows) == 0 && identical(local_feature, "Chol")) {
    chol_rows <- sd2a_lipids[
      sd2a_lipids$`Lipid Species` == "Cholesterol",
      c("Peak ID", "Lipid Class", "Lipid Category", "Lipid Species"),
      drop = FALSE
    ]
    if (nrow(chol_rows) > 0) {
      candidate_rows <- chol_rows
      match_rule <- "cholesterol_to_chol"
    }
  }

  if (nrow(candidate_rows) == 0 && grepl("^SM [0-9]+:[0-9]+$", local_feature)) {
    sm_species <- sub("^SM ", "SM d", local_feature)
    sm_rows <- sd2a_lipids[
      sd2a_lipids$`Lipid Species` == sm_species,
      c("Peak ID", "Lipid Class", "Lipid Category", "Lipid Species"),
      drop = FALSE
    ]
    if (nrow(sm_rows) > 0) {
      candidate_rows <- sm_rows
      match_rule <- "sm_add_d"
    }
  }

  if (nrow(candidate_rows) == 0 && grepl("^PE P-[0-9]+:[0-9]+$", local_feature)) {
    pe_species <- sub("^PE P-", "PE_P ", local_feature)
    pe_rows <- sd2a_lipids[
      sd2a_lipids$`Lipid Species` == pe_species,
      c("Peak ID", "Lipid Class", "Lipid Category", "Lipid Species"),
      drop = FALSE
    ]
    if (nrow(pe_rows) > 0) {
      candidate_rows <- pe_rows
      match_rule <- "pe_plasmalogen_prefix"
    }
  }

  if (nrow(candidate_rows) == 0 && grepl("^Cer [0-9]+:[0-9]+$", local_feature)) {
    cer_total <- sub("^Cer ", "", local_feature)
    cer_rows <- sd2a_lipids[
      sd2a_lipids$`Lipid Species` %in% paste0(c("Cer d", "Cer m", "Cer t"), cer_total),
      c("Peak ID", "Lipid Class", "Lipid Category", "Lipid Species"),
      drop = FALSE
    ]
    if (nrow(cer_rows) > 0) {
      candidate_rows <- cer_rows
      match_rule <- "ceramide_backbone_collapse"
    }
  }

  candidate_rows <- unique(candidate_rows)
  if (nrow(candidate_rows) == 1) {
    mapping_rows[[i]] <- data.frame(
      local_feature = local_feature,
      peak_id = candidate_rows$`Peak ID`,
      sd2a_class = candidate_rows$`Lipid Class`,
      sd2a_category = candidate_rows$`Lipid Category`,
      sd2a_species = candidate_rows$`Lipid Species`,
      match_rule = match_rule,
      status = "kept",
      drop_reason = NA_character_,
      stringsAsFactors = FALSE
    )
  } else if (nrow(candidate_rows) == 0) {
    mapping_rows[[i]] <- data.frame(
      local_feature = local_feature,
      peak_id = NA_character_,
      sd2a_class = NA_character_,
      sd2a_category = NA_character_,
      sd2a_species = NA_character_,
      match_rule = NA_character_,
      status = "dropped",
      drop_reason = "no_safe_match",
      stringsAsFactors = FALSE
    )
  } else {
    mapping_rows[[i]] <- data.frame(
      local_feature = local_feature,
      peak_id = paste(candidate_rows$`Peak ID`, collapse = ";"),
      sd2a_class = paste(candidate_rows$`Lipid Class`, collapse = ";"),
      sd2a_category = paste(candidate_rows$`Lipid Category`, collapse = ";"),
      sd2a_species = paste(candidate_rows$`Lipid Species`, collapse = ";"),
      match_rule = match_rule,
      status = "dropped",
      drop_reason = "ambiguous_multiple_sd2a_rows",
      stringsAsFactors = FALSE
    )
  }
}

mapping_df <- do.call(rbind, mapping_rows)
write.csv(mapping_df, output_mapping, row.names = FALSE, quote = TRUE)

kept_mapping <- mapping_df[mapping_df$status == "kept", c("local_feature", "peak_id"), drop = FALSE]
aligned_matrix <- sd2a_intensity[match(kept_mapping$peak_id, sd2a_intensity$`Peak ID`), , drop = FALSE]
aligned_matrix[[1]] <- kept_mapping$local_feature
colnames(aligned_matrix)[1] <- "Feature"

aligned_matrix$order_idx <- match(aligned_matrix$Feature, local_features)
aligned_matrix <- aligned_matrix[order(aligned_matrix$order_idx), , drop = FALSE]
aligned_matrix$order_idx <- NULL

write.csv(aligned_matrix, output_matrix, row.names = FALSE, quote = FALSE)

cat("Wrote aligned matrix:", output_matrix, "\n")
cat("Wrote mapping table:", output_mapping, "\n")
cat("Kept features:", nrow(kept_mapping), "\n")
cat("Dropped features:", sum(mapping_df$status == "dropped"), "\n")
