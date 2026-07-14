# Figure 3

Figure 3 scripts are run from the repository root and use public repository paths.

## Standard Figure 3 Workflow

- `01_deseq2.R` writes DESeq2 outputs to `outputs/results/figure_3` and `outputs/figures/figure_3`.
- `02_enrichment_analysis.sh` runs enrichment analysis from Figure 3 DESeq2 tables.
- `03_enrichment_barplot.R` and `04_volcano_plot.r` generate Figure 3 plots from public inputs and intermediate outputs.
- `05_ssgsea.r` computes ssGSEA scores and plots from public inputs and intermediate outputs.
- `src/06_define_gene_signatures.R` reads pairwise DESeq2 tables from `outputs/results/figure_3` and writes MRE RNA gene signature `.RData` files to the same directory.
- `07_ssgsea_survival_analysis.R` runs CGGA and TCGA ssGSEA survival analyses from the Figure 3 gene signatures and existing cohort RDS caches in `data/intermediate/figure_3/survival`. It writes KM/CoxPH outputs to `outputs/figures/figure_3/survival_ssgsea`.
- `tcga_cgga/` contains standalone CGGA and TCGA preparation scripts that write survival cohort caches to `data/intermediate/figure_3/survival`.

The standalone CGGA cache-preparation script uses raw CGGA files from:

```text
data/raw/external/cgga/
```

The standalone TCGA cache-preparation script uses `TCGAbiolinks` with GDC open-access STAR count data under:

```text
data/raw/external/tcga/GDCdata/
```

cBioPortal clinical progression annotations for TCGA cache preparation are read from:

```text
data/raw/external/tcga/tcga_cbioportal_data_clinical_patient.txt
```

## GBM CARE HPC Workflow

`gbm_care/` contains cluster-oriented scripts for the GBM CARE single-cell and BayesPrism analyses used in Figure 3. These scripts are included for transparency but are not part of the standard local reproducible workflow.

Large GBM CARE single-cell inputs are expected under:

```text
data/raw/external/gbm_care_reference/
data/raw/external/idh_mut_gbm_care/
```

Expected large input files include:

- `meta_data_qc.RDS`
- `celltype_meta_data_2025_01_08.RDS`
- `*_umi_counts.RDS`
- `idh_mut_gbm_care/GSE326221_RAW/*_matrix.mtx.gz`
- `idh_mut_gbm_care/GSE326221_RAW/*_filtered_feature_bc_matrix.h5`
- `idh_mut_gbm_care/meta_data/snrna_celltype_meta_data.RDS`

These files may be absent from the public repository because they are too large. Cached HPC-derived intermediates are kept under:

```text
data/intermediate/figure_3/gbm_care/IDH-WT/
data/intermediate/figure_3/gbm_care/IDH-Mut/
```

These cached files let the downstream GBM CARE scripts rerun without repeating the HPC workflow:

- `BayesPrism_res_GBM-CARE_reannotated.rds`
- `dds_malignant_gbmcare_wt.rds`

GBM CARE result tables are written to:

```text
outputs/results/figure_3/gbm_care/IDH-WT/
outputs/results/figure_3/gbm_care/IDH-Mut/
```

The IDH-WT and IDH-Mut BayesPrism cell-fraction scripts also write long-format cell-type and malignant-state fractions to `outputs/results/bayesprism_idhwt_fractions_{type,state}_long.csv` and `outputs/results/bayesprism_idhmut_fractions_{type,state}_long.csv`.

GBM CARE figures are written to:

```text
outputs/figures/figure_3/gbm_care/IDH-WT/
outputs/figures/figure_3/gbm_care/IDH-Mut/
```

The GBM CARE HPC scripts are split by IDH status under `gbm_care/hpc/IDH-WT/` and `gbm_care/hpc/IDH-Mut/`; submit job scripts from the repository root on the HPC system.
