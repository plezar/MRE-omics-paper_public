#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
ENRICHMENT_SCRIPT="${PROJECT_ROOT}/src/enrichment_analysis.R"
FIGURE4_RESULTS="${PROJECT_ROOT}/outputs/results/figure_4"
INPUT_ROOT="${FIGURE4_RESULTS}/glmm_DEA_deseq2_format"
OUT_ROOT="${FIGURE4_RESULTS}/enrichment"

run_enrichment() {
  local input_csv="$1"
  local out_dir="$2"

  if [[ ! -f "$input_csv" ]]; then
    echo "Skipping missing input: $input_csv" >&2
    return 0
  fi

  echo "Running enrichment for ${input_csv#"${PROJECT_ROOT}/"}"
  Rscript "$ENRICHMENT_SCRIPT" -i "$input_csv" -o "$out_dir" --minGSSize 2
}

# IDHwt pairwise
run_enrichment "${INPUT_ROOT}/IDHwt_StE_vs_SoF.csv" "${OUT_ROOT}/IDHwt/StiffElasticVsSoftFluidic"
run_enrichment "${INPUT_ROOT}/IDHwt_StE_vs_SoE.csv" "${OUT_ROOT}/IDHwt/StiffElasticVsSoftElastic"
run_enrichment "${INPUT_ROOT}/IDHwt_SoE_vs_SoF.csv" "${OUT_ROOT}/IDHwt/SoftElasticVsSoftFluidic"
run_enrichment "${INPUT_ROOT}/IDHwt_Stiff_vs_Soft.csv" "${OUT_ROOT}/IDHwt/StiffVsSoft"

# IDHmut pairwise
run_enrichment "${INPUT_ROOT}/IDHmut_StE_vs_SoF.csv" "${OUT_ROOT}/IDHmut/StiffElasticVsSoftFluidic"
run_enrichment "${INPUT_ROOT}/IDHmut_StE_vs_SoE.csv" "${OUT_ROOT}/IDHmut/StiffElasticVsSoftElastic"
run_enrichment "${INPUT_ROOT}/IDHmut_SoE_vs_SoF.csv" "${OUT_ROOT}/IDHmut/SoftElasticVsSoftFluidic"
run_enrichment "${INPUT_ROOT}/IDHmut_Stiff_vs_Soft.csv" "${OUT_ROOT}/IDHmut/StiffVsSoft"

# IDHwt one-vs-all
run_enrichment "${INPUT_ROOT}/IDHwt_StE_vs_All.csv" "${OUT_ROOT}/IDHwt/StiffElasticVsAll"
run_enrichment "${INPUT_ROOT}/IDHwt_SoE_vs_All.csv" "${OUT_ROOT}/IDHwt/SoftElasticVsAll"
run_enrichment "${INPUT_ROOT}/IDHwt_SoF_vs_All.csv" "${OUT_ROOT}/IDHwt/SoftFluidicVsAll"

# IDHmut one-vs-all
run_enrichment "${INPUT_ROOT}/IDHmut_StE_vs_All.csv" "${OUT_ROOT}/IDHmut/StiffElasticVsAll"
run_enrichment "${INPUT_ROOT}/IDHmut_SoE_vs_All.csv" "${OUT_ROOT}/IDHmut/SoftElasticVsAll"
run_enrichment "${INPUT_ROOT}/IDHmut_SoF_vs_All.csv" "${OUT_ROOT}/IDHmut/SoftFluidicVsAll"
