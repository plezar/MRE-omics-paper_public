# Figure 6

`00_prepare_data/` builds the ROI-level MRI feature table and Reactome pathway response files used for the Figure 6 teacher-model workflow. Run scripts from the repository root in this order:

1. `python figure_6/00_prepare_data/01_compute_trimmean_mri.py`
2. Optional: `python figure_6/00_prepare_data/02_compute_patch_ftrs_mri.py`
3. `Rscript figure_6/00_prepare_data/03_prepare_train_dta.R`
4. `Rscript figure_6/00_prepare_data/04_reactome_ssgsea_response.R`
5. Optional screening plots: `Rscript figure_6/00_prepare_data/05_plot_lmm.R`
6. `bash figure_6/00_prepare_data/06_save_candidate_pathways.sh`
7. `bash figure_6/01_train_models/02_run_nested_lopo_regression_01.sh RESPONSE.csv`
8. Optional patched-feature model: `bash figure_6/01_train_models/02_run_nested_lopo_regression_02.sh RESPONSE.csv`
9. `Rscript figure_6/01_train_models/06_plot_nrmse.r` and, when both model runs are available, `Rscript figure_6/01_train_models/03_plot_nrmse_patched.R`

The preparation scripts read MRI data from `data/raw/mri`, clinical data from `data/raw/clinical`, and the Figure 3 DESeq2 object from `outputs/results/figure_3/dds.rds`. They write feature and training tables to `data/intermediate/figure_6`, pathway responses to `outputs/results/figure_6/response`, and figures to `outputs/figures/figure_6`. The candidate-pathway filename list is `data/raw/figure_6/candidate_pathways.csv`.

`01_train_models/` reads the training table and parameter files from `data/intermediate/figure_6`, and candidate response files from `outputs/results/figure_6/response/candidates`. New nested-LOPO model results are written to `outputs/results/figure_6/train_models`; nRMSE figures are written to `outputs/figures/figure_6`. The committed legacy result cache used by the plotting scripts is stored in `data/intermediate/figure_6/train_models/results_git`.
