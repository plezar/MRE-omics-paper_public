#!/usr/bin/env Rscript

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(file_arg) == 0) stop("Unable to determine script path.")
script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[[1]]), mustWork = TRUE))
source(file.path(script_dir, "04_run_survival_analysis.R"))
run_figure6_cptac_survival()
