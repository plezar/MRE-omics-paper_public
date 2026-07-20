# CPTAC MGMT-STP27 and survival analysis

These scripts reproduce the Figure 6 CPTAC external-data workflow.

Inputs are read from `data/raw/external/cptac`, including the cached count matrix, CPTAC clinical tables, and methylation inputs. The optional `01_gdc_rnaseq_prepare.sh` script expects the downloaded GDC UUID folders at `data/raw/external/cptac/GDC_CPTAC_GBM` and regenerates the cached count matrix there.

Run from the repository root:

```sh
Rscript figure_6/02_external_data/03_CPTAC/02_cptac_deseq2.R
Rscript figure_6/02_external_data/03_CPTAC/03_cptac_mgmtstp27.R
Rscript figure_6/02_external_data/03_CPTAC/04_run_cptac_survival.R
```

The DESeq2 object and MGMT predictions are written to `data/intermediate/figure_6/cptac`. Survival tables are written to `outputs/results/figure_6/survival_analysis`, and CPTAC PDFs are written to `outputs/figures/figure_6/survival_analysis`.

`mgmtstp27` must be installed before running the MGMT prediction script.
