#!/usr/bin/env bash
set -euo pipefail

PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../" && pwd)"
INPUT_DIR="${PROJECT_ROOT}/data/raw/external/cptac/GDC_CPTAC_GBM"
OUTPUT_DIR="${PROJECT_ROOT}/data/raw/external/cptac"

Rscript "${PROJECT_ROOT}/figure_6/02_external_data/03_CPTAC/01_gdc_rnaseq_prepare.R" \
  --input_dir "${INPUT_DIR}" \
  --out_prefix "${OUTPUT_DIR}/count_matrix" \
  --count_col unstranded
