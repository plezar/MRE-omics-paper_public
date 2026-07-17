#!/bin/bash
#$ -M mzarodn2@nd.edu   # Email address for job notification
#$ -m abe            # Send mail when job begins, ends and aborts
#$ -pe smp 8      # Specify parallel environment and legal core size
#$ -q long           # Specify queue
#$ -N lopo       # Specify job name
#$ -cwd
set -euo pipefail

module load R/4.4.0/

cd "${SGE_O_WORKDIR:-$PWD}" || exit 1

DATA_DIR="data/intermediate/figure_6"
PARAM_DIR="data/intermediate/figure_6/param/02"
RESPONSE_DIR="data/intermediate/figure_6/response/candidates"
JOBS=7
RESPONSE_CSV=${1:?Usage: $0 RESPONSE.csv}

Rscript figure_6/01_train_models/01_run_nested_lopo_regression.R \
    --train-data "$DATA_DIR/teacher_model_train_data.csv" \
    --feature-modalities "$PARAM_DIR/teacher_model_trimmean_feature_modalities.csv" \
    --modality-combinations "$PARAM_DIR/teacher_model_trimmean_feature_modality_pairs.csv" \
    --response-data "$RESPONSE_DIR/$RESPONSE_CSV" \
    --n-permutations 1000 \
    --output-dir "data/intermediate/figure_6/train_models/02/${RESPONSE_CSV%.csv}" \
    --jobs "$JOBS"

#qsub figure_6/01_train_models/02_run_nested_lopo_regression_02.sh REACTOME_ELECTRIC_TRANSMISSION_ACROSS_GAP_JUNCTIONS.csv
#qsub figure_6/01_train_models/02_run_nested_lopo_regression_02.sh REACTOME_CDH11_HOMOTYPIC_AND_HETEROTYPIC_INTERACTIONS.csv
