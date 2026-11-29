# Project structure

| Folder | What goes in it | Rule |
|--------|-----------------|------|
| `data/raw/` | Raw data, downloaded by `scripts/download_data.py` | Read-only, not committed |
| `data/processed/` | Data derived from raw data (preprocessed matrices, PCA) | Rebuilt by the workflow |
| `metadata/` | Data sources, licenses, checksums, data dictionary | Committed |
| `scripts/` | Download script and one script per workflow step or task | Committed |
| `config/` | Workflow settings (`config.yaml`) | Committed |
| `workflow/` | `Snakefile` | Committed |
| `notebooks/` | Exploration, outputs cleared | Committed |
| `reports/` | Quarto report source and bibliography | Source committed, HTML not |
| `results/` | Everything the workflow produces (`metrics.tsv`, per-task folders, logs) | Rebuilt, not committed |
| `docs/` | This file, the decision log | Committed |
| `envs/` | Conda exports of the Pixi environment | Generated |
| `containers/` | `Dockerfile` and `apptainer.def`, built from `pixi.lock` | Committed |
| `.github/workflows/` | The reproduce-from-a-clean-clone check | Committed |
