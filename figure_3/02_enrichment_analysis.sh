#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
ENRICHMENT_SCRIPT="${PROJECT_ROOT}/src/02_enrichment_analysis.R"
FIGURE3_RESULTS="${PROJECT_ROOT}/outputs/results/figure_3"
FIGURE3_OUTROOT="${FIGURE3_RESULTS}/enrichment"

run_enrichment() {
  local input_csv="$1"
  local out_dir="$2"

  if [[ ! -f "$input_csv" ]]; then
    echo "Skipping missing input: $input_csv" >&2
    return 0
  fi

  echo "Running enrichment for ${input_csv#"${PROJECT_ROOT}/"}"
  Rscript "$ENRICHMENT_SCRIPT" -i "$input_csv" -o "$out_dir"
}

# WT pairwise
run_enrichment "${FIGURE3_RESULTS}/deseq2_wt_stiffelastic_vs_softfluidic.csv" "${FIGURE3_OUTROOT}/WT/StiffElasticVsSoftFluidic"
run_enrichment "${FIGURE3_RESULTS}/deseq2_wt_stiffelastic_vs_softelastic.csv" "${FIGURE3_OUTROOT}/WT/StiffElasticVsSoftElastic"
run_enrichment "${FIGURE3_RESULTS}/deseq2_wt_softfluidic_vs_softelastic.csv" "${FIGURE3_OUTROOT}/WT/SoftFluidicVsSoftElastic"

# MUT pairwise
run_enrichment "${FIGURE3_RESULTS}/deseq2_mut_stiffelastic_vs_softfluidic.csv" "${FIGURE3_OUTROOT}/MUT/StiffElasticVsSoftFluidic"
run_enrichment "${FIGURE3_RESULTS}/deseq2_mut_stiffelastic_vs_softelastic.csv" "${FIGURE3_OUTROOT}/MUT/StiffElasticVsSoftElastic"
run_enrichment "${FIGURE3_RESULTS}/deseq2_mut_softfluidic_vs_softelastic.csv" "${FIGURE3_OUTROOT}/MUT/SoftFluidicVsSoftElastic"
run_enrichment "${FIGURE3_RESULTS}/deseq2_mut_stiffelastic_vs_softfluidic_collapsed.csv" "${FIGURE3_OUTROOT}/MUT/StiffElasticVsSoftFluidicCollapsed"

# WT one-vs-all
run_enrichment "${FIGURE3_RESULTS}/deseq2_wt_stiffelastic_vs_all.csv" "${FIGURE3_OUTROOT}/WT/StiffElasticVsAll"
run_enrichment "${FIGURE3_RESULTS}/deseq2_wt_softelastic_vs_all.csv" "${FIGURE3_OUTROOT}/WT/SoftElasticVsAll"
run_enrichment "${FIGURE3_RESULTS}/deseq2_wt_softfluidic_vs_all.csv" "${FIGURE3_OUTROOT}/WT/SoftFluidicVsAll"

# MUT one-vs-all
run_enrichment "${FIGURE3_RESULTS}/deseq2_mut_stiffelastic_vs_all.csv" "${FIGURE3_OUTROOT}/MUT/StiffElasticVsAll"
run_enrichment "${FIGURE3_RESULTS}/deseq2_mut_softelastic_vs_all.csv" "${FIGURE3_OUTROOT}/MUT/SoftElasticVsAll"
run_enrichment "${FIGURE3_RESULTS}/deseq2_mut_softfluidic_vs_all.csv" "${FIGURE3_OUTROOT}/MUT/SoftFluidicVsAll"

# Interaction model
run_enrichment "${FIGURE3_RESULTS}/deseq2_int_stiffelastic_vs_softelastic.csv" "${FIGURE3_OUTROOT}/INT/StiffElasticVsSoftElastic"
run_enrichment "${FIGURE3_RESULTS}/deseq2_int_softfluidic_vs_softelastic.csv" "${FIGURE3_OUTROOT}/INT/SoftFluidicVsSoftElastic"
