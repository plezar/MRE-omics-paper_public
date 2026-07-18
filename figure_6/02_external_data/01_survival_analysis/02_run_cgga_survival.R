#!/usr/bin/env Rscript

cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd_args, value = TRUE)
script_path <- normalizePath(sub("^--file=", "", file_arg[[1]]), mustWork = TRUE)
script_dir <- dirname(script_path)

source(file.path(script_dir, "01_reactome_survival_analysis.R"))
run_figure6_reactome_survival(run_cgga = TRUE, run_tcga = FALSE)
