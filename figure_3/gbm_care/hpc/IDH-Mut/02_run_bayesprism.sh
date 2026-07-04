#!/bin/bash
#$ -M mzarodn2@nd.edu   # Email address for job notification
#$ -m abe            # Send mail when job begins, ends and aborts
#$ -pe smp 10     # Specify parallel environment and legal core size
#$ -q long           # Specify queue
#$ -N bayes_idhmut       # Specify job name

cd "${SGE_O_WORKDIR:-$PWD}"
conda activate bioinfo
Rscript figure_3/gbm_care/hpc/IDH-Mut/02_run_bayesprism.R
