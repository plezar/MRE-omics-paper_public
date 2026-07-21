# Integrative MR elastography and multi-omics characterize biomechanical heterogeneity in adult-type diffuse glioma patients

Public inputs and analysis scripts for reproducing the paper figures.

## Structure

- `data/raw/` — public input data, organized by modality.
- `data/intermediate/` — generated intermediate tables and cached inputs.
- `outputs/` — generated figures, results, and derived data.
- `figure_1/` through `figure_6/` — figure-specific scripts.
- `src/` — shared R/Python functions and label configuration.
- `Makefile` — standard figure workflows.
- `environment.yml` — Conda environment, Python dependencies, R, and system libraries.
- `renv.lock` — R package versions managed by `renv`.

Run commands from the repository root. Large inputs may not be included in the public repository; for resource-heavy scripts, the Makefile uses intermediate caches.

## Environment

Create the Conda environment and restore R packages with:

```bash
conda env create -f environment.yml
conda activate mre-omics
R -e 'renv::restore()'
```

## Makefile

Run all standard workflows sequentially:

```bash
make
# or
make all
```

Run one figure workflow:

```bash
make figure_1
make figure_2
# ... through figure_6
```

Useful overrides:

```bash
make R=/path/to/Rscript
make PYTHON=/path/to/python
make FIGURE1_CONDA_ENV=environment-name
```
