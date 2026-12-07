# scPCALinBench

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24901212.svg)](https://doi.org/10.5281/zenodo.24901212)

**How far do PCA and a linear model go in single-cell analysis?** A reproducible benchmark of "PCA + linear model" baselines against published single-cell tools, on seven standard tasks.

**Author:** Huifa Li (ORCID [0009-0009-5806-385X](https://orcid.org/0009-0009-5806-385X)) · CBIO7501 capstone · **Publication:** none yet

## Project description

New single-cell methods are increasingly deep-learning models, yet many widely used tools are, at their core, PCA followed by a linear model, and a recent benchmark of perturbation prediction found that none of the deep models it tested beat simple linear baselines (Ahlmann-Eltze et al., *Nat Methods* 2025, doi:10.1038/s41592-025-02772-6). Here "PCA + linear model" means a linear dimension reduction (PCA or SVD) followed by a classical method without a neural network: a linear or generalised linear model, or a distance- or cluster-based step. Each task below is implemented as a short Python baseline (NumPy, SciPy, scikit-learn) and scored, in one workflow, against reference tools that run in the same environment.

| Task | PCA + linear baseline | Compared with | Data |
|---|---|---|---|
| Clustering | PCA → k-means / Gaussian mixture | Scanpy kNN graph → Leiden | pancreas, PBMC 3k |
| Label transfer | query projected into reference PCA → logistic regression / kNN | Scanpy `ingest` | pancreas |
| Batch correction | linear correction of PCs (regression on batch; Harmony's algorithm in NumPy) | harmonypy, ComBat | pancreas |
| Perturbation strength | E-distance to control on the first PCs | E-distance on all genes; scperturb as a check | Norman 2019 |
| Perturbation detection | control-neighbour signature in PCA space → LDA → mixture (Mixscape's steps) | target-gene expression; control cells as a null | Norman 2019 |
| Perturbation prediction | gene embedding by PCA → ridge (Ahlmann-Eltze et al.) | no change; mean change; additive model | Norman 2019 |
| Denoising | low-rank SVD reconstruction; ALRA's steps in NumPy | held-out values | PBMC 3k |

R tools (Seurat, Symphony, Mixscape, ALRA) and deep-learning models are not run; why is recorded in `docs/decisions.md`.

## Scientific question

Across standard single-cell tasks, how much of the performance of specialised and deep-learning tools is already reached by PCA followed by a linear model? For each task: how close does the baseline come to the tool it is compared with, how sensitive is it to the number of PCs and variable genes, and where does it clearly fail?

## Results in brief

Headline settings: 2,000 variable genes, 30 PCs (rank 30 for denoising), mean over five seeds; these are the settings `pixi run reproduce` runs. Every number comes from `results/metrics.tsv` and is recomputed by the report.

| Task | Metric | PCA + linear baseline | Compared with |
|---|---|---|---|
| Clustering (pancreas, batch-corrected PCs, 14 clusters) | ARI | 0.459 (Gaussian mixture) | 0.669 (Leiden, same number of clusters) |
| Label transfer (pancreas, each technology held out) | macro-F1 | 0.772 (logistic regression) | 0.603 (Scanpy `ingest`) |
| Batch correction (pancreas) | batch entropy | 0.393 (Harmony's algorithm in NumPy) | 0.435 (harmonypy), 0.271 (ComBat) |
| Perturbation strength (236 perturbations) | Spearman with all-gene E-distance | 0.98 to 0.996 over 10 to 50 PCs | – |
| Perturbation detection (102 single perturbations) | separability AUROC | 0.814 | 0.497 (null) |
| Perturbation prediction, unseen singles | Pearson of expression change | 0.494 (ridge) | 0.491 (mean change) |
| Perturbation prediction, doubles | Pearson of expression change | 0.680 (ridge) | 0.833 (additive) |
| Denoising (PBMC 3k, 10% of values hidden) | Pearson at hidden values | 0.702 (low rank), 0.528 (ALRA steps) | – (masked data) |
| Denoising, likely biological zeros | share kept at zero | 0.79 (low rank), 0.92 (ALRA steps) | 1 (masked data) |

The answer depends on the task: the linear baselines win label transfer, come close on batch correction, keep the ranking of perturbation strength almost exactly and match the mean-change baseline for unseen perturbations; Leiden clustering and the additive model for double perturbations do clearly better.

## Reproduce the results

Requirements: [Pixi](https://pixi.prefix.dev/latest/) and an internet connection (about 1 GB of downloads), on Linux or macOS (on Windows use WSL2).

```bash
git clone https://github.com/LFD-byte/scPCALinBench.git && cd scPCALinBench
pixi run reproduce
```

`pixi run reproduce` installs the exact software versions in `pixi.lock`, then runs the Snakemake workflow (settings in `config/config.yaml`) at the headline settings: its first steps download the raw data and verify their checksums, one job per dataset, so the small datasets are analysed while the large one is still downloading; it then renders the report `reports/scpcalinbench-report.html`. From a fresh clone, downloads included, it took 8 min 45 s on the author's MacBook Pro, and 7 min 23 s to 9 min 54 s on GitHub's Linux machines (the Reproduce check). Most of the variation comes from how fast Zenodo serves the 699 MB Norman 2019 file. Fresh-clone runs gave the same metrics, row for row, as the author's working copy.

**Hardware of these timings:** MacBook Pro 14-inch, Apple M5 Pro, 24 GB memory, macOS Tahoe 26.7.2; Pixi's package cache was already filled, so a first installation takes longer.

`pixi run sensitivity` adds the other numbers of variable genes (1,000 and 4,000) to every task; the full grid took 13 min 14 s for the workflow alone on the same machine. Two runs of the full grid gave identical metrics (5,544 rows).

**Outputs:** `results/metrics.tsv` (one row per task, dataset, method, setting, seed and metric), one folder per task in `results/`, logs in `results/logs/`, and the report.

**In a container:** the same software, built from `pixi.lock`, is published as a Docker image by the `Container` workflow, which also reruns the whole analysis inside the image before publishing it. With [Docker](https://docs.docker.com/get-docker/) instead of Pixi, from the project folder:

```bash
docker pull ghcr.io/lfd-byte/scpcalinbench:1.0.1
docker run --rm --platform linux/amd64 -v "$PWD":/work -w /work ghcr.io/lfd-byte/scpcalinbench:1.0.1 \
  bash -c "snakemake --cores 4 && quarto render reports/scpcalinbench-report.qmd"
```

A saved copy (`scpcalinbench_1.0.1.tar.gz`, for `docker load`) is attached to the v1.0.1 release; `containers/README.md` explains how to build the image yourself and how to use it with Apptainer.

## Data and licenses

| Dataset | Used for | Identifier | License |
|---|---|---|---|
| 3k PBMCs, 10x Genomics (2,700 cells) | clustering, denoising | [10x dataset page](https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0) | CC BY 4.0 |
| Human pancreas, scIB task (16,382 cells, 9 technologies) | clustering, label transfer, batch correction | doi:10.6084/m9.figshare.12420968 | CC BY 4.0 |
| Norman 2019 Perturb-seq, scPerturb (111,445 cells; 47,423 used) | perturbation tasks | doi:10.5281/zenodo.13350497 | CC BY 4.0 |

All data are public and third-party; none is stored in Git. `pixi run download` fetches the files listed in `metadata/sources.tsv`, verifies their checksums and makes them read-only. Details: `metadata/README.md`.

## Data availability

All three datasets analysed here are publicly available under CC BY 4.0 from the sources and identifiers in the table above; their download URLs and checksums are in `metadata/sources.tsv` and `metadata/checksums.sha256`. No new data were generated. Processed data, metric tables, figures and the HTML report are not stored in Git; `pixi run reproduce` regenerates all of them from the raw files. The code is in this repository and in the tagged release cited below.

## Repository contents

`config/` settings · `scripts/` one script per step, baselines and `ref_*.py` reference tools · `workflow/Snakefile` · `reports/` Quarto report · `metadata/` sources and checksums · `docs/` folder guide (`structure.md`) and decision log (`decisions.md`) · `containers/` Docker and Apptainer · `.github/workflows/` the reproduce check and the container build.

## Cite

Li, H. *scPCALinBench: PCA + linear model baselines for single-cell analysis* (software). Zenodo, doi:[10.5281/zenodo.24901212](https://doi.org/10.5281/zenodo.24901212). This DOI always points to the latest version; each release also has its own DOI on Zenodo (v1.0.1: [10.5281/zenodo.24901213](https://doi.org/10.5281/zenodo.24901213)). Full metadata in `CITATION.cff` (GitHub's "Cite this repository").

## Licenses

Code: MIT (`LICENSE`). Report text and figures: CC BY 4.0. Third-party data keep the licenses listed above.

## Contact

Questions and problems: open an issue at <https://github.com/LFD-byte/scPCALinBench/issues>.
