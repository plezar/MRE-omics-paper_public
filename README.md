# MRE Omics Paper Public

This repository contains public analysis inputs and figure-generation scripts for the MRE omics paper.

## Structure

- `data/raw/`: public raw input data grouped by modality.
- `data/raw/mri/`: anonymized MRI files, with one patient directory per letter ID (`A`, `B`, etc.).
- `figure_1/`: scripts and outputs for Figure 1.
- `figure_2/`: scripts and outputs for Figure 2.
- `figure_3/`: scripts and outputs for Figure 3.
- `src/`: reusable Python/R functions and shared label configuration.

## Figure 1 Axial Slice Script

`figure_1/01_plot_axial_slices.py` resolves MRI files from relative paths under `data/raw/mri` and plots `Segmentation.nii.gz`, `HTS.nii.gz`, and `MRE_abnormality` over `healthy_mask.nii.gz`. Run it from the repository root so paths such as `data/raw/mri/A/Segmentation.nii.gz` resolve correctly.

`MRE_abnormality` is generated in memory from `MRE/Gabs.nii` and `MRE/Y.nii` after mean normalization by `norm_mask.nii.gz`, using `normalize_by_mask()` and `classify_mre_abnormality()` in `src/mre.py`; the generated profile is not written to disk.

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

`figure_3/gbm_care/` contains cluster-oriented GBM CARE single-cell and BayesPrism scripts used for Figure 3. They are included for transparency but are not part of the standard local reproducible workflow.

Large GBM CARE single-cell inputs are expected under `data/raw/external/gbm_care_reference/` and `data/raw/external/idh_mut_gbm_care/` and may be absent from the public repository. Cached HPC-derived intermediates are kept under `data/intermediate/figure_3/gbm_care/IDH-WT/` and `data/intermediate/figure_3/gbm_care/IDH-Mut/` so downstream Figure 3 GBM CARE scripts can be rerun without repeating the HPC steps. Result tables are written to matching subdirectories under `outputs/results/figure_3/gbm_care/`, and figures are written to matching subdirectories under `outputs/figures/figure_3/gbm_care/`.

## Figure 3 Enrichment Script

`figure_3/02_enrichment_analysis.sh` runs `src/02_enrichment_analysis.R` over the Figure 3 DESeq2 result tables in `outputs/results/figure_3`.

Enrichment outputs are written under `outputs/results/figure_3/enrichment`.

`figure_3/03_enrichment_barplot.R` reads those enrichment outputs and writes pairwise GO ORA barplots to `outputs/figures/figure_3/enrichment_barplot`. Shared enrichment plotting helpers live in `src/enrichment_plotting.R`.

`figure_3/04_volcano_plot.r` reads pairwise DESeq2 tables from `outputs/results/figure_3` and writes volcano plots plus `volcano_plot_summary.csv` to `outputs/figures/figure_3/volcano`. The shared volcano plotting helper and MRE profile palettes live in `src/plotting.R`.

`figure_3/06_ssgsea.r` reads the Figure 3 DESeq2 object from `outputs/results/figure_3/dds.rds` and transcriptomic gene-set inputs from `data/raw/transcriptomics/gene_sets`. It computes legacy ssGSEA score comparisons for vascular atlas, ECM, Nomura, Wang, and Garofano signatures. Figures are written to `outputs/figures/figure_3/ssgsea`, and cell-type ssGSEA scores are written to `outputs/results/figure_3/celltype_ssgsea_scores.csv`. Shared cluster-comparison plotting helpers live in `src/MEM_cluster_comparisons.R`.
