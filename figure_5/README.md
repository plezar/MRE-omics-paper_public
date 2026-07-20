# Figure 5

Figure 5 scripts are run from the repository root and use public repository paths.

## Osetrova Lipidomics Integration Workflow

- `01_align_sd2a_to_local_features.R` aligns the public local lipid feature names in `data/raw/lipidomics/Lipids_Normalized.csv` to the Osetrova SD2A supplementary lipid identifiers in `data/raw/lipidomics/osetrova_integration/41467_2024_48734_MOESM5_ESM.xlsx`.
- It writes `SD2A_human_intensities_aligned.csv` and `SD2A_human_feature_mapping.csv` to `outputs/data/figure_5`.
- `02_compute_lipidomic_abnormality.R` uses the aligned SD2A matrix, the SD2B region mapping, and the region blacklist to build coarse-region reference medians and compute tumor-sample lipidomic abnormality scores.
- It writes `SD2A_normal_profiles_median.csv` to `outputs/data/figure_5` and `lipidomic_abnormality_spearman.csv` to `outputs/results/figure_5`.
- `03_plot_lipidomic_abnormality_associations.R` joins the lipidomic abnormality matrix to the public lipidomics annotation, the public clinical MRE table, and the Figure 2 cluster assignments.
- It writes `lipidomic_abnormality_mre_associations.csv` to `outputs/results/figure_5` and writes `lipidomic_abnormality_by_mre_cluster.pdf` to `outputs/figures/figure_5`.
- `04_lipid_clustering.R` clusters local lipid features and combines tumor lipid expression, lipidomic abnormality profiles, and lipid category/class annotations into a heatmap, then writes lipid cluster assignments.
- It writes `lipid_cluster_ht.pdf` to `outputs/figures/figure_5` and `lipid_clustering.csv` to `outputs/results/figure_5`.
- `05_lipid_mem_analysis.R` joins lipidomics, lipid cluster assignments, and Figure 2 MRE cluster assignments to model lipid abundance differences across MRE clusters within GBM and IDH-mutant glioma samples.
- It writes `lipid_GBM_MEM.pdf` and `lipid_Glioma_MEM.pdf` to `outputs/figures/figure_5`, plus `lipid_GBM_MEM_stats_within.rds` and `lipid_Glioma_MEM_stats_within.rds` to `outputs/results/figure_5`.
- `06_lipid_mem_enrichment_analysis.R` reads the MEM statistics and lipid cluster annotations, then runs directional enrichment tests over lipid class, category, and lipid cluster annotations.
- It writes the combined IDHmut and IDHwt barplot `lipid_mem_enrichment.pdf` to `outputs/figures/figure_5`.
- `06_lipid_celltype_heatmap.R` combines malignant, oligodendrocyte, excitatory-neuron, and inhibitory-neuron BayesPrism fractions with Figure 2 MRE clusters and a white-matter lipidomic abnormality strip between the lipid and cell-type heatmaps. It reads the public IDHwt and IDHmut long-format BayesPrism tables and maps their patient-and-cluster fractions to lipidomics samples. It z-scores heatmap cell types within IDHwt and IDHmut samples independently, fits two-sided linear models for IDHwt Oligo and Malignant fractions against each lipidomic-abnormality reference region, writes results to `outputs/results/figure_5/idhwt_celltype_abnormality_lm.csv`, and writes `lipid_celltype_heatmap.pdf` plus a white-matter effect-size plot with significance indicators to `outputs/figures/figure_5`.
- `08_lmm_lipidomic_abnormality_mri_features.R` joins IDH-WT (GBM) white-matter lipidomic abnormality to continuous MRI features and MRE stiffness/viscosity. It fits one standardized linear mixed model per feature with a patient random intercept, writes the joined data and model summary to `outputs/results/figure_5`, and writes separate marginal-R2 and fixed-effect plots to `outputs/figures/figure_5`.
