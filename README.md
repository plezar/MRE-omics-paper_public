# MRE Omics Paper Public

This repository contains public analysis inputs and figure-generation scripts for the MRE omics paper.

## Structure

- `data/raw/`: public raw input data grouped by modality.
- `data/raw/mri/`: anonymized MRI files, with one patient directory per letter ID (`A`, `B`, etc.).
- `figure_1/`: scripts and outputs for Figure 1.
- `figure_2/`: scripts and outputs for Figure 2.
- `figure_3/`: scripts and outputs for Figure 3.
- `figure_4/`: scripts and outputs for Figure 4.
- `figure_5/`: scripts and outputs for Figure 5.
- `src/`: reusable Python/R functions and shared label configuration.

## CRC Sync Scripts

- `push_to_crc.sh`: syncs local `data/` to CRC.
- `pull_from_crc.sh`: syncs CRC `data/` back to local.

## Reproducible Environment

The Conda environment and R packages are recorded separately. `environment.yml` records the Conda packages, Python dependencies, R itself, and system libraries. `renv.lock` records the R package versions installed through CRAN or Bioconductor.

To recreate the environment:

```bash
conda env create -f environment.yml
conda activate mre-omics
R -e 'renv::restore()'
```

To update the environment files after installing or changing dependencies:

```bash
conda activate mre-omics
conda env export --no-builds > environment.yml
R
```

```r
renv::snapshot()
q()
```

## Makefile workflow

Run `make` or `make all` from the repository root to run the figure workflows sequentially. Each workflow prints a start and success message; a missing cached input or a failed script stops the build.

Individual figure workflows can be run with `make figure_1`, `make figure_2`, and so on. Set `R` or `PYTHON` to override the `Rscript` or `python3` executable, for example `make R=/path/to/Rscript`. Figure 1 runs through the `mre-omics` Conda environment by default; override it with `make FIGURE1_CONDA_ENV=environment-name`.

The Makefile intentionally does not run CRC sync scripts, survival-cache preparation, LOPO model training, or raw GBM CARE/HPC workflows. Downstream analyses that consume existing caches are included, including the approved cached GBM CARE fraction/malignant-expression/Nomura workflows and Figure 6 survival/nRMSE plotting workflows. No output or stamp files are tracked, so `make all` reruns the allowed workflow each time.

## Figure 1 Axial Slice Script

`figure_1/01_plot_axial_slices.py` resolves MRI files from relative paths under `data/raw/mri` and plots `Segmentation.nii.gz`, `HTS.nii.gz`, and `MRE_abnormality` over `healthy_mask.nii.gz`. Run it from the repository root so paths such as `data/raw/mri/A/Segmentation.nii.gz` resolve correctly.

`MRE_abnormality` is generated in memory from `MRE/Gabs.nii` and `MRE/Y.nii` after mean normalization by `norm_mask.nii.gz`, using `normalize_by_mask()` and `classify_mre_abnormality()` in `src/mri.py`; the generated profile is not written to disk.

Figure 1 outputs are written to `outputs/figures/figure_1`.

## Figure 1 Voxel Parquet Script

`figure_1/02_compile_voxel_parquet.py` compiles tumor voxels from public MRI files under `data/raw/mri`. It reads `Segmentation.nii.gz` for tumor regions, `nCET_Segmentation.nii.gz` when present for the `net` column, and computes `mre_profile` in memory from mean-normalized `MRE/Gabs.nii` and `MRE/Y.nii`.

The output keeps the legacy voxel parquet schema and is written to `data/intermediate/figure_1/normalized_voxels_tumor.parquet`. MRI volumes are mean-normalized by `norm_mask.nii.gz` except `FA`, `ADC`, `MTT`, `VAI_vessel_size_image`, `VAI_peak_shift_image`, and `HTS`.

## Figure 1 MRE Abnormality Script

`figure_1/03_plot_mre_abnormality.r` reads `data/intermediate/figure_1/normalized_voxels_tumor.parquet` and plots MRE abnormality summaries from normalized `MRE_Gabs_wmnorm_mean` and `MRE_Y_wmnorm_mean` voxel values. MRE profile labels are computed in R from centered log-transformed Gabs/Y values; the parquet `mre_profile` column is not used by this script.

The script uses `src/labels.yaml` for profile, anatomical region, vessel type, HTS, and NET labels, colors, and plotting order. It writes figures to `outputs/figures/figure_1` and writes ICC diagnostics to `outputs/results/figure_1/mre_abnormality_icc_diagnostics.csv`.

## Figure 1 MEM MRI Script

`figure_1/04_mem_mri.r` reads `data/intermediate/figure_1/normalized_voxels_tumor.parquet` and reconstructs `tumor_voxels_mre_profile_all.pdf` from the legacy voxel-level MRE profile analysis. It uses tumor voxel MRE profile labels plus ADC, FA, CBV, MTT, K2, and VAI vessel size values, fits the same MRE-profile mixed models, and writes the figure to `outputs/figures/figure_1`.

Model fit caches are written to `outputs/results/figure_1` to keep reruns practical.

## Figure 2 ROI MRE Cluster Script

`figure_2/01_cluster_roi.r` reads ROI-level MRE measurements from `data/raw/clinical/MRE_measurements_MRE_space.csv`, joins patient metadata, fits the legacy random-intercept residual models for stiffness and fluidity, and clusters scaled residuals with `ConsensusClusterPlus`.

It writes cluster assignments and diagnostics to `outputs/results/figure_2`, and writes the cluster validation, residual heatmap, k=3 consensus heatmap, estimated-mean, scatter, and model-comparison figures to `outputs/figures/figure_2`.

## Figure 2 Summary Heatmap Script

`figure_2/02_summary_heatmap.r` reads ROI measurements, ROI analyte coverage, patient metadata, and Figure 2 MRE cluster assignments to recreate the legacy dataset summary heatmap.

It writes `dataset_heatmap.pdf` to `outputs/figures/figure_2`.

`figure_2/02_summary_heatmap_2.r` uses the same inputs but expands the view to patient-by-ROI columns for ROIs 1-7. It shows ROI-level omics availability, segmentation class, and MRE profile assignment with grey cells for unavailable or unassigned ROI data.

It writes `dataset_heatmap_2.pdf` to `outputs/figures/figure_2`.

## Figure 3 DESeq2 Script

`figure_3/01_deseq2.R` reads Figure 2 MRE cluster assignments from `outputs/results/figure_2/MRE_clusters.csv`, transcriptomics counts from `data/raw/transcriptomics/totalRNA_ComBat_corrected.csv`, and RNA sample annotations from `data/raw/transcriptomics/Anno_RNA_CLEAN_minimal.csv`.

It runs the legacy DESeq2 contrasts for IDHwt, IDHmut, one-vs-all, pairwise, collapsed IDHmut stiff-vs-soft, and cluster-by-tumor-type interaction models. DESeq2 tables and the DE gene count summary are written to `outputs/results/figure_3`; `DE_genes_numbers.pdf` is written to `outputs/figures/figure_3`.

## Figure 3 GBM CARE HPC Scripts

`figure_3/gbm_care/` contains cluster-oriented GBM CARE single-cell and BayesPrism scripts used for Figure 3. The raw-data preparation and BayesPrism/HPC workflows are included for transparency but are not part of the standard local reproducible workflow. The root Makefile permits only the cache-consuming downstream fraction, malignant-expression, and Nomura ssGSEA scripts.

Large GBM CARE single-cell inputs are expected under `data/raw/external/gbm_care_reference/` and `data/raw/external/idh_mut_gbm_care/` and may be absent from the public repository. Cached HPC-derived intermediates are kept under `data/intermediate/figure_3/gbm_care/IDH-WT/` and `data/intermediate/figure_3/gbm_care/IDH-Mut/` so downstream Figure 3 GBM CARE scripts can be rerun without repeating the HPC steps. Result tables are written to matching subdirectories under `outputs/results/figure_3/gbm_care/`, and figures are written to matching subdirectories under `outputs/figures/figure_3/gbm_care/`.

## Figure 3 Enrichment Script

`figure_3/02_enrichment_analysis.sh` runs `src/enrichment_analysis.R` over the Figure 3 DESeq2 result tables in `outputs/results/figure_3`.

Enrichment outputs are written under `outputs/results/figure_3/enrichment`.

`figure_3/03_enrichment_barplot.R` reads those enrichment outputs and writes pairwise GO ORA barplots to `outputs/figures/figure_3/enrichment_barplot`. Shared enrichment plotting helpers live in `src/enrichment_plotting.R`.

`figure_3/04_volcano_plot.r` reads pairwise DESeq2 tables from `outputs/results/figure_3` and writes volcano plots plus `volcano_plot_summary.csv` to `outputs/figures/figure_3/volcano`. The shared volcano plotting helper and MRE profile palettes live in `src/plotting.R`.

`src/define_signature_genes.R` reads pairwise DESeq2 tables from `outputs/results/figure_3` and writes Entrez, Ensembl, and symbol MRE RNA gene signature `.RData` files to `outputs/results/figure_3`.

`figure_3/06_ssgsea.r` reads the Figure 3 DESeq2 object from `outputs/results/figure_3/dds.rds` and transcriptomic gene-set inputs from `data/raw/transcriptomics/gene_sets`. It computes legacy ssGSEA score comparisons for vascular atlas, ECM, Nomura, Wang, and Garofano signatures. Figures are written to `outputs/figures/figure_3/ssgsea`, and cell-type ssGSEA scores are written to `outputs/results/figure_3/celltype_ssgsea_scores.csv`. Shared cluster-comparison plotting helpers live in `src/LMM_emmeans.r`.

## Figure 4 Proteomics Imputation And Normalization Script

`figure_4/01_impute_proteomics.R` reads the raw proteomics `MSnSet` object from `data/raw/proteomics/RAWProteomicMSnbase.rds`, filters features with more than 50% missing values, imputes remaining missing values with `missForest`, and produces both VSN-normalized and quantile-normalized proteomics objects.

It writes missingness and PCA PDFs to `outputs/figures/figure_4`, and writes the imputed, VSN-normalized, and quantile-normalized `MSnSet` objects to `outputs/data/figure_4`.

## Figure 4 Proteomics GLMM Script

`figure_4/02_differential_analysis_proteomics.R` reads the VSN-normalized proteomics object from `outputs/data/figure_4/ProteomicMSnbaseImputedNorm.rds`, proteomics sample annotations from `data/raw/proteomics/Annotation_proteomics_minimal.csv`, and Figure 2 MRE cluster assignments from `outputs/results/figure_2/MRE_clusters.csv`.

It reproduces the legacy proteomics GLMM differential-abundance contrasts for GBM and Glioma, writes contrast tables to `outputs/results/figure_4/glmm_DEA`, writes DESeq2-style enrichment tables to `outputs/results/figure_4/glmm_DEA_deseq2_format`, saves combined RDS result objects to `outputs/results/figure_4`, and writes `DE_protein_numbers.pdf` to `outputs/figures/figure_4`. It uses the shared `theme_paper()` helper from `src/plotting.R`; no separate `src/utils.R` is needed.

`figure_4/04_enrichment_analysis.sh` runs `src/enrichment_analysis.R` over the Figure 4 DESeq2-style proteomics tables in `outputs/results/figure_4/glmm_DEA_deseq2_format` with `--minGSSize 2`.

Enrichment outputs are written under `outputs/results/figure_4/enrichment`.

`figure_4/03_volcano_plot.r` reads proteomics GLMM contrast tables from `outputs/results/figure_4/glmm_DEA` and writes volcano plots plus `volcano_plot_summary.csv` to `outputs/figures/figure_4/volcano`. It uses the shared volcano plotting helper and palettes from `src/plotting.R`; no separate `src/utils.R` is needed.

`figure_4/04_enrichment_barplot.R` reads Figure 4 enrichment results from `outputs/results/figure_4/enrichment` and writes pairwise GO ORA barplots to `outputs/figures/figure_4/enrichment_barplot`. It uses the shared barplot helpers from `src/enrichment_plotting.R` and the shared palettes from `src/plotting.R`; no separate `src/utils.R` is needed.

## Figure 4 Metabolomics MEM Script

`figure_4/05_metabolomics.r` reads normalized metabolomics values from `data/raw/metabolomics/Metabolites_norm.csv`, metabolomics annotations from `data/raw/metabolomics/metab_anno_minimal.csv`, and Figure 2 MRE cluster assignments from `outputs/results/figure_2/MRE_clusters.csv`.

It reproduces the legacy metabolite MRE-cluster mixed-model plots for IDH-wild-type and IDH-mutant samples. Figures are written to `outputs/figures/figure_4/metabolomics`, and summary/results files are written to `outputs/results/figure_4/metabolomics`. Shared cluster-comparison helpers live in `src/LMM_emmeans.r`.

## Figure 5 Osetrova Lipidomics Integration Scripts

`figure_5/01_align_sd2a_to_local_features.R` reads the public lipid matrix from `data/raw/lipidomics/Lipids_Normalized.csv` and the Osetrova supplementary workbook from `data/raw/lipidomics/osetrova_integration/41467_2024_48734_MOESM5_ESM.xlsx`. It applies the legacy feature-matching rules and writes `SD2A_human_intensities_aligned.csv` plus `SD2A_human_feature_mapping.csv` to `outputs/data/figure_5`.

`figure_5/02_compute_lipidomic_abnormality.R` reads the aligned SD2A matrix, the same Osetrova workbook, `data/raw/lipidomics/osetrova_integration/SD2B_region_coarse_mapping.csv`, and `data/raw/lipidomics/osetrova_integration/region_blacklist.txt`. It computes coarse-region median reference profiles from SD2A/SD2B and writes `SD2A_normal_profiles_median.csv` to `outputs/data/figure_5` plus `lipidomic_abnormality_spearman.csv` to `outputs/results/figure_5`.

`figure_5/03_plot_lipidomic_abnormality_associations.R` reads the Figure 5 abnormality matrix from `outputs/results/figure_5/lipidomic_abnormality_spearman.csv`, lipidomics sample annotations from `data/raw/lipidomics/Lipidomics_Annotation_minimal.csv`, ROI MRE measurements from `data/raw/clinical/MRE_measurements_MRE_space.csv`, and Figure 2 cluster assignments from `outputs/results/figure_2/MRE_clusters.csv`. It writes `lipidomic_abnormality_mre_associations.csv` to `outputs/results/figure_5` and writes the cluster comparison plot to `outputs/figures/figure_5`.

`figure_5/06_lipid_celltype_heatmap.R` combines three selected lipid measurements with malignant, oligodendrocyte, excitatory-neuron, and inhibitory-neuron BayesPrism fractions, Figure 2 MRE clusters, and white-matter lipidomic abnormality scores. It uses the public IDHwt and IDHmut long-format BayesPrism tables in `outputs/results`, mapping patient-and-cluster fractions to lipidomics samples. It z-scores each heatmap cell type within IDHwt and IDHmut samples independently, fits two-sided IDHwt Oligo and Malignant fraction versus lipidomic-abnormality linear models, writes their results to `outputs/results/figure_5/idhwt_celltype_abnormality_lm.csv`, and writes the heatmap plus a white-matter effect-size plot with significance indicators to `outputs/figures/figure_5`.

## Figure 6 Preparation

`figure_6/00_prepare_data/` builds the Figure 6 ROI-level MRI teacher features and Reactome pathway response tables. It reads public MRI and clinical inputs from `data/raw`, writes prepared tables and pathway responses to `data/intermediate/figure_6`, and writes mixed-model screening figures to `outputs/figures/figure_6`. See `figure_6/README.md` for the run order.

## Figure 6 Model Training

`figure_6/01_train_models/` runs the nested leave-one-patient-out random-forest models using the prepared Figure 6 training data and candidate pathway responses. Model results are written to `data/intermediate/figure_6/train_models`, and nRMSE figures are written to `outputs/figures/figure_6`.
