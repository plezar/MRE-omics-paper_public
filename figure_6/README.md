# Figure 6

`00_prepare_data/` builds the ROI-level MRI feature table and Reactome pathway response files used for the Figure 6 teacher-model workflow. Run scripts from the repository root in this order:

1. `python figure_6/00_prepare_data/01_compute_trimmean_mri.py`
2. Optional: `python figure_6/00_prepare_data/02_compute_patch_ftrs_mri.py`
3. `Rscript figure_6/00_prepare_data/03_prepare_train_dta.R`
4. `Rscript figure_6/00_prepare_data/04_reactome_ssgsea_response.R`
5. `Rscript figure_6/00_prepare_data/05_eval_lmm.R`
6. Optional screening plots: `Rscript figure_6/00_prepare_data/06_plot_lmm.R`
7. `bash figure_6/00_prepare_data/07_save_candidate_pathways.sh`
8. `bash figure_6/01_train_models/02_run_nested_lopo_regression_01.sh RESPONSE.csv`
9. Optional patched-feature model: `bash figure_6/01_train_models/02_run_nested_lopo_regression_02.sh RESPONSE.csv`
10. `Rscript figure_6/01_train_models/06_plot_nrmse.r` and, when both model runs are available, `Rscript figure_6/01_train_models/03_plot_nrmse_patched.R`
11. `Rscript figure_6/02_external_data/01_survival_analysis/01_reactome_survival_analysis.R` (or run `02_run_cgga_survival.R` and `03_run_tcga_survival.R` separately)

The preparation scripts read MRI data from `data/raw/mri`, clinical data from `data/raw/clinical`, and the Figure 3 DESeq2 object from `outputs/results/figure_3/dds.rds`. They write feature, training, and pathway-response tables to `data/intermediate/figure_6`, and figures to `outputs/figures/figure_6`. The candidate-pathway filename list is `data/raw/figure_6/candidate_pathways.csv`.

`05_eval_lmm.R` writes standardized stiffness and viscosity fixed-effect estimates and standard errors to `data/intermediate/figure_6/pathway_lmm_summary.csv`. `06_plot_lmm.R` writes the top-ten marginal-R² plot (`lmm_plot.pdf`) and its matched fixed-effect plot (`lmm_fixed_effects.pdf`), both 6.05 × 3 inches, to `outputs/figures/figure_6`.

`01_train_models/` reads the training table, parameter files, and candidate response files from `data/intermediate/figure_6`. Nested-LOPO model results are written to `data/intermediate/figure_6/train_models`; nRMSE figures are written to `outputs/figures/figure_6`.

`02_external_data/01_survival_analysis/` scores the two Figure 6 candidate Reactome pathways in the cached CGGA and TCGA GBM cohorts from `data/intermediate/figure_3/survival`. It reads the corresponding Figure 6 response files from `data/intermediate/figure_6/response/candidates`, writes CoxPH summary tables to `outputs/results/figure_6/survival_analysis`, and writes Kaplan–Meier and CoxPH PDFs to `outputs/figures/figure_6/survival_analysis`.

`02_external_data/gbm_care/01_ssgsea_scrnaseq.r` reads the cached IDH-WT GBM CARE counts and metadata from `data/intermediate/figure_3/gbm_care/IDH-WT`. It writes the H5AD handoff to `data/intermediate/figure_6/gbm_care`, score tables to `outputs/results/figure_6/gbm_care/04_ssgsea_scrnaseq`, and figures to `outputs/figures/figure_6/gbm_care`. The companion `02_dim_reduction.ipynb` reads that H5AD and writes its dimensional-reduction figures to the same Figure 6 figure directory.

`02_external_data/03_CPTAC/` contains the CPTAC RNA-seq, MGMT-STP27, and survival workflow. It reads CPTAC inputs from `data/raw/external/cptac`, writes the DESeq2 object and MGMT predictions to `data/intermediate/figure_6/cptac`, and writes survival results and PDFs to `outputs/results/figure_6/survival_analysis` and `outputs/figures/figure_6/survival_analysis`. See its local `README.md` for the run order.
