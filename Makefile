SHELL := /bin/bash

ROOT := $(abspath $(dir $(lastword $(MAKEFILE_LIST))))
R ?= Rscript
PYTHON ?= python
FIGURE1_CONDA_ENV ?= mre-omics
CONDA_RUN ?= conda run --no-capture-output

.PHONY: all \
	figure_1 figure_2 figure_3 figure_4 figure_5 figure_6 \
	figure_1_axial figure_1_voxels figure_1_abnormality figure_1_mem \
	figure_2_clusters figure_2_heatmap \
	figure_3_deseq2 figure_3_enrichment figure_3_enrichment_plot \
	figure_3_volcano figure_3_ssgsea figure_3_signatures \
	figure_3_mut_fractions figure_3_wt_fractions \
	figure_3_wt_malignant figure_3_wt_nomura figure_3_survival \
	figure_4_impute figure_4_differential figure_4_enrichment \
	figure_4_volcano figure_4_enrichment_plot figure_4_metabolomics \
	figure_5_align figure_5_abnormality figure_5_associations \
	figure_5_clustering figure_5_mem figure_5_mem_enrichment \
	figure_5_celltype figure_5_lmm \
	figure_6_trimmean figure_6_patch figure_6_train_data \
	figure_6_response figure_6_eval_lmm figure_6_lmm figure_6_candidates \
	figure_6_nrmse figure_6_nrmse_patched \
	figure_6_cgga_survival figure_6_tcga_survival figure_6_cptac_survival

all: figure_6

# Figure 1

figure_1: figure_1_mem

figure_1_mem: figure_1_abnormality
	@printf '==> Figure 1 MEM MRI\n'
	@cd "$(ROOT)" && $(CONDA_RUN) -n "$(FIGURE1_CONDA_ENV)" $(R) figure_1/04_mem_mri.r
	@printf '<== Figure 1 MEM MRI: succeeded\n'

figure_1_abnormality: figure_1_voxels
	@printf '==> Figure 1 MRE abnormality\n'
	@cd "$(ROOT)" && $(CONDA_RUN) -n "$(FIGURE1_CONDA_ENV)" $(R) figure_1/03_plot_mre_abnormality.r
	@printf '<== Figure 1 MRE abnormality: succeeded\n'

figure_1_voxels: figure_1_axial
	@printf '==> Figure 1 voxel parquet\n'
	@cd "$(ROOT)" && $(CONDA_RUN) -n "$(FIGURE1_CONDA_ENV)" $(PYTHON) figure_1/02_compile_voxel_parquet.py
	@printf '<== Figure 1 voxel parquet: succeeded\n'

figure_1_axial:
	@printf '==> Figure 1 axial slices\n'
	@cd "$(ROOT)" && $(CONDA_RUN) -n "$(FIGURE1_CONDA_ENV)" $(PYTHON) figure_1/01_plot_axial_slices.py
	@printf '<== Figure 1 axial slices: succeeded\n'

# Figure 2

figure_2: figure_2_heatmap

figure_2_heatmap: figure_2_clusters
	@printf '==> Figure 2 summary heatmap\n'
	@cd "$(ROOT)" && $(R) figure_2/02_summary_heatmap.r
	@printf '<== Figure 2 summary heatmap: succeeded\n'

figure_2_clusters:
	@printf '==> Figure 2 ROI clustering\n'
	@cd "$(ROOT)" && $(R) figure_2/01_cluster_roi.r
	@printf '<== Figure 2 ROI clustering: succeeded\n'

# Figure 3. The GBM CARE targets below are explicit cache-only exceptions.

figure_3: figure_3_survival

figure_3_survival: figure_3_wt_nomura
	@for path in \
		data/intermediate/figure_3/survival/CGGA-325.rds \
		data/intermediate/figure_3/survival/CGGA-693.rds \
		data/intermediate/figure_3/survival/TCGA-GBM.rds \
		data/intermediate/figure_3/survival/TCGA-LGG.rds; do \
		if [[ ! -f "$(ROOT)/$$path" ]]; then \
			printf 'ERROR: missing required survival cache: %s\n' "$$path" >&2; \
			exit 1; \
		fi; \
	done
	@printf '==> Figure 3 ssGSEA survival analysis\n'
	@cd "$(ROOT)" && $(R) figure_3/07_ssgsea_survival_analysis.R
	@printf '<== Figure 3 ssGSEA survival analysis: succeeded\n'

figure_3_wt_nomura: figure_3_wt_malignant
	@printf '==> Figure 3 WT GBM CARE Nomura ssGSEA\n'
	@cd "$(ROOT)" && $(R) figure_3/gbm_care/hpc/IDH-WT/05_ssgsea_nomura_gbm.r
	@printf '<== Figure 3 WT GBM CARE Nomura ssGSEA: succeeded\n'

figure_3_wt_malignant: figure_3_wt_fractions
	@printf '==> Figure 3 WT GBM CARE malignant expression\n'
	@cd "$(ROOT)" && $(R) figure_3/gbm_care/hpc/IDH-WT/04_deseq2_bayesprism_malignant_expression.r
	@printf '<== Figure 3 WT GBM CARE malignant expression: succeeded\n'

figure_3_wt_fractions: figure_3_mut_fractions
	@cd "$(ROOT)" && test -f data/intermediate/figure_3/gbm_care/IDH-WT/BayesPrism_res_GBM-CARE_reannotated.rds
	@printf '==> Figure 3 WT GBM CARE cell fractions\n'
	@cd "$(ROOT)" && $(R) figure_3/gbm_care/hpc/IDH-WT/03_bayesprism_cell_fractions.R
	@printf '<== Figure 3 WT GBM CARE cell fractions: succeeded\n'

figure_3_mut_fractions: figure_3_signatures
	@cd "$(ROOT)" && test -f data/intermediate/figure_3/gbm_care/IDH-Mut/BayesPrism_res_GBM-CARE_reannotated.rds
	@printf '==> Figure 3 IDH-Mut GBM CARE cell fractions\n'
	@cd "$(ROOT)" && $(R) figure_3/gbm_care/hpc/IDH-Mut/03_bayesprism_cell_fractions.R
	@printf '<== Figure 3 IDH-Mut GBM CARE cell fractions: succeeded\n'

figure_3_signatures: figure_3_ssgsea
	@printf '==> Figure 3 RNA signatures\n'
	@cd "$(ROOT)" && $(R) src/define_signature_genes.R
	@printf '<== Figure 3 RNA signatures: succeeded\n'

figure_3_ssgsea: figure_3_volcano
	@cd "$(ROOT)" && test -f outputs/results/figure_3/dds.rds
	@printf '==> Figure 3 ssGSEA\n'
	@cd "$(ROOT)" && $(R) figure_3/05_ssgsea.r
	@printf '<== Figure 3 ssGSEA: succeeded\n'

figure_3_volcano: figure_3_enrichment_plot
	@printf '==> Figure 3 volcano plots\n'
	@cd "$(ROOT)" && $(R) figure_3/04_volcano_plot.r
	@printf '<== Figure 3 volcano plots: succeeded\n'

figure_3_enrichment_plot: figure_3_enrichment
	@printf '==> Figure 3 enrichment barplots\n'
	@cd "$(ROOT)" && $(R) figure_3/03_enrichment_barplot.R
	@printf '<== Figure 3 enrichment barplots: succeeded\n'

figure_3_enrichment: figure_3_deseq2
	@printf '==> Figure 3 enrichment analysis\n'
	@cd "$(ROOT)" && bash figure_3/02_enrichment_analysis.sh
	@printf '<== Figure 3 enrichment analysis: succeeded\n'

figure_3_deseq2:
	@printf '==> Figure 3 DESeq2\n'
	@cd "$(ROOT)" && $(R) figure_3/01_deseq2.R
	@printf '<== Figure 3 DESeq2: succeeded\n'

# Figure 4

figure_4: figure_4_metabolomics

figure_4_metabolomics: figure_4_enrichment_plot
	@printf '==> Figure 4 metabolomics\n'
	@cd "$(ROOT)" && $(R) figure_4/06_metabolomics.r
	@printf '<== Figure 4 metabolomics: succeeded\n'

figure_4_enrichment_plot: figure_4_volcano
	@printf '==> Figure 4 enrichment barplots\n'
	@cd "$(ROOT)" && $(R) figure_4/05_enrichment_barplot.R
	@printf '<== Figure 4 enrichment barplots: succeeded\n'

figure_4_volcano: figure_4_enrichment
	@printf '==> Figure 4 volcano plots\n'
	@cd "$(ROOT)" && $(R) figure_4/03_volcano_plot.r
	@printf '<== Figure 4 volcano plots: succeeded\n'

figure_4_enrichment: figure_4_differential
	@printf '==> Figure 4 enrichment analysis\n'
	@cd "$(ROOT)" && bash figure_4/04_enrichment_analysis.sh
	@printf '<== Figure 4 enrichment analysis: succeeded\n'

figure_4_differential: figure_4_impute
	@printf '==> Figure 4 proteomics differential analysis\n'
	@cd "$(ROOT)" && $(R) figure_4/02_differential_analysis_proteomics.R
	@printf '<== Figure 4 proteomics differential analysis: succeeded\n'

figure_4_impute:
	@printf '==> Figure 4 proteomics imputation\n'
	@cd "$(ROOT)" && $(R) figure_4/01_impute_proteomics.R
	@printf '<== Figure 4 proteomics imputation: succeeded\n'

# Figure 5

figure_5: figure_5_lmm

figure_5_lmm: figure_5_celltype
	@printf '==> Figure 5 lipidomic abnormality MRI mixed models\n'
	@cd "$(ROOT)" && $(R) figure_5/08_lmm_lipidomic_abnormality_mri_features.R
	@printf '<== Figure 5 lipidomic abnormality MRI mixed models: succeeded\n'

figure_5_celltype: figure_5_mem_enrichment
	@printf '==> Figure 5 lipid cell-type heatmap\n'
	@cd "$(ROOT)" && $(R) figure_5/07_lipid_celltype_heatmap.R
	@printf '<== Figure 5 lipid cell-type heatmap: succeeded\n'

figure_5_mem_enrichment: figure_5_mem
	@printf '==> Figure 5 lipid MEM enrichment\n'
	@cd "$(ROOT)" && $(R) figure_5/06_lipid_mem_enrichment_analysis.R
	@printf '<== Figure 5 lipid MEM enrichment: succeeded\n'

figure_5_mem: figure_5_clustering
	@printf '==> Figure 5 lipid MEM analysis\n'
	@cd "$(ROOT)" && $(R) figure_5/05_lipid_mem_analysis.R
	@printf '<== Figure 5 lipid MEM analysis: succeeded\n'

figure_5_clustering: figure_5_associations
	@printf '==> Figure 5 lipid clustering\n'
	@cd "$(ROOT)" && $(R) figure_5/04_lipid_clustering.R
	@printf '<== Figure 5 lipid clustering: succeeded\n'

figure_5_associations: figure_5_abnormality
	@printf '==> Figure 5 lipidomic abnormality associations\n'
	@cd "$(ROOT)" && $(R) figure_5/03_plot_lipidomic_abnormality_associations.R
	@printf '<== Figure 5 lipidomic abnormality associations: succeeded\n'

figure_5_abnormality: figure_5_align
	@printf '==> Figure 5 lipidomic abnormality\n'
	@cd "$(ROOT)" && $(R) figure_5/02_compute_lipidomic_abnormality.R
	@printf '<== Figure 5 lipidomic abnormality: succeeded\n'

figure_5_align:
	@printf '==> Figure 5 SD2A lipid alignment\n'
	@cd "$(ROOT)" && $(R) figure_5/01_align_sd2a_to_local_features.R
	@printf '<== Figure 5 SD2A lipid alignment: succeeded\n'

# Figure 6. LOPO training and all GBM CARE workflows are intentionally absent.

figure_6: figure_6_cptac_survival

figure_6_cptac_survival: figure_6_tcga_survival
	@cd "$(ROOT)" && test -f data/intermediate/figure_6/cptac/dds.rds
	@cd "$(ROOT)" && test -f data/intermediate/figure_6/cptac/mgmtstp27_predictions.tsv
	@printf '==> Figure 6 CPTAC survival analysis\n'
	@cd "$(ROOT)" && $(R) figure_6/02_external_data/03_CPTAC/04_run_cptac_survival.R
	@printf '<== Figure 6 CPTAC survival analysis: succeeded\n'

figure_6_tcga_survival: figure_6_cgga_survival
	@cd "$(ROOT)" && test -f data/intermediate/figure_3/survival/TCGA-GBM.rds
	@printf '==> Figure 6 TCGA survival analysis\n'
	@cd "$(ROOT)" && $(R) figure_6/02_external_data/01_survival_analysis/03_run_tcga_survival.R
	@printf '<== Figure 6 TCGA survival analysis: succeeded\n'

figure_6_cgga_survival: figure_6_nrmse_patched
	@cd "$(ROOT)" && test -f data/intermediate/figure_3/survival/CGGA-325.rds
	@cd "$(ROOT)" && test -f data/intermediate/figure_3/survival/CGGA-693.rds
	@printf '==> Figure 6 CGGA survival analysis\n'
	@cd "$(ROOT)" && $(R) figure_6/02_external_data/01_survival_analysis/02_run_cgga_survival.R
	@printf '<== Figure 6 CGGA survival analysis: succeeded\n'

figure_6_nrmse_patched: figure_6_nrmse
	@cd "$(ROOT)" && test -f data/intermediate/figure_6/train_models/01/REACTOME_ELECTRIC_TRANSMISSION_ACROSS_GAP_JUNCTIONS/summary_metrics.csv
	@cd "$(ROOT)" && test -f data/intermediate/figure_6/train_models/02/REACTOME_ELECTRIC_TRANSMISSION_ACROSS_GAP_JUNCTIONS/summary_metrics.csv
	@printf '==> Figure 6 patched nRMSE comparison\n'
	@cd "$(ROOT)" && $(R) figure_6/01_train_models/03_plot_nrmse_patched.R
	@printf '<== Figure 6 patched nRMSE comparison: succeeded\n'

figure_6_nrmse: figure_6_candidates
	@cd "$(ROOT)" && test -f data/intermediate/figure_6/train_models/01/REACTOME_ELECTRIC_TRANSMISSION_ACROSS_GAP_JUNCTIONS/summary_metrics.csv
	@cd "$(ROOT)" && test -f data/intermediate/figure_6/train_models/01/REACTOME_ELECTRIC_TRANSMISSION_ACROSS_GAP_JUNCTIONS/permutation_nrmse_scores.csv
	@printf '==> Figure 6 nRMSE plot\n'
	@cd "$(ROOT)" && $(R) figure_6/01_train_models/06_plot_nrmse.r
	@printf '<== Figure 6 nRMSE plot: succeeded\n'

figure_6_candidates: figure_6_lmm
	@printf '==> Figure 6 candidate pathway cache\n'
	@cd "$(ROOT)" && bash figure_6/00_prepare_data/07_save_candidate_pathways.sh
	@printf '<== Figure 6 candidate pathway cache: succeeded\n'

figure_6_lmm: figure_6_eval_lmm
	@printf '==> Figure 6 LMM plots\n'
	@cd "$(ROOT)" && $(R) figure_6/00_prepare_data/06_plot_lmm.R
	@printf '<== Figure 6 LMM plots: succeeded\n'

figure_6_eval_lmm: figure_6_response
	@printf '==> Figure 6 pathway LMM evaluation\n'
	@cd "$(ROOT)" && $(R) figure_6/00_prepare_data/05_eval_lmm.R
	@printf '<== Figure 6 pathway LMM evaluation: succeeded\n'

figure_6_response: figure_6_train_data
	@printf '==> Figure 6 Reactome response scores\n'
	@cd "$(ROOT)" && $(R) figure_6/00_prepare_data/04_reactome_ssgsea_response.R
	@printf '<== Figure 6 Reactome response scores: succeeded\n'

figure_6_train_data: figure_6_patch
	@printf '==> Figure 6 teacher-model training data\n'
	@cd "$(ROOT)" && $(R) figure_6/00_prepare_data/03_prepare_train_dta.R
	@printf '<== Figure 6 teacher-model training data: succeeded\n'

figure_6_patch: figure_6_trimmean
	@printf '==> Figure 6 MRI patch features\n'
	@cd "$(ROOT)" && $(PYTHON) figure_6/00_prepare_data/02_compute_patch_ftrs_mri.py
	@printf '<== Figure 6 MRI patch features: succeeded\n'

figure_6_trimmean:
	@printf '==> Figure 6 MRI trimmed-mean features\n'
	@cd "$(ROOT)" && $(PYTHON) figure_6/00_prepare_data/01_compute_trimmean_mri.py
	@printf '<== Figure 6 MRI trimmed-mean features: succeeded\n'
