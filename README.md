# scPCALinBench

**How far do PCA and a linear model go in single-cell analysis?** A reproducible benchmark of "PCA + linear model" baselines against published single-cell tools.

**Author:** Huifa Li (ORCID [0009-0009-5806-385X](https://orcid.org/0009-0009-5806-385X))

## Project description

New single-cell methods are increasingly deep-learning models, yet many widely used tools are, at their core, PCA followed by a linear model, and a recent benchmark of perturbation prediction found that none of the deep models it tested beat simple linear baselines (Ahlmann-Eltze et al., *Nat Methods* 2025, doi:10.1038/s41592-025-02772-6). Here "PCA + linear model" means a linear dimension reduction (PCA or SVD) followed by a classical method without a neural network: a linear or generalised linear model, or a distance- or cluster-based step. The aim is to implement each task below as a short, readable Python baseline (NumPy, SciPy, scikit-learn), run them in one workflow, and score each against its reference tool.

| Task | PCA + linear recipe | Reference tool |
|---|---|---|
| Clustering | PCA → k-means / GMM | Scanpy, Seurat (kNN graph → Leiden), SC3 |
| Label transfer | project query into reference PCA → logistic regression / kNN | Seurat, Symphony |
| Batch correction | per-cluster linear correction of PCs | Harmony, ComBat |
| Perturbation detection | subtract control neighbours in PCA space → LDA | Mixscape |
| Perturbation strength | E-distance to control in PCA space | scPerturb |
| Perturbation prediction | PCA embeddings of genes and perturbations → ridge | Ahlmann-Eltze baseline |
| Denoising | low-rank SVD reconstruction | ALRA |

These seven tasks form release `v1.0.0`. Trajectory (Slingshot), differential abundance (Milo), spatial domains (BANKSY), scATAC LSI (Signac) and multi-omics (MOFA+) follow later.

## Scientific question

Across standard single-cell tasks, how much of the performance of specialised and deep-learning tools is already reached by PCA followed by a linear model? For each task: how close does the baseline come to its reference tool on the same data, how sensitive is it to the number of PCs and variable genes, and where does it clearly fail? Metrics: adjusted Rand index (clustering), macro-F1 (label transfer), batch mixing vs. label conservation (batch correction), correlation of predicted vs. observed expression change (perturbations). Results are reported as the gap to the reference tool, not as pass or fail. Deep models are not retrained; their scores are quoted from the cited benchmarks.

## GitHub repo

<https://github.com/LFD-byte/scPCALinBench> (public: only code and metadata for public data).

## Data and licenses

| Dataset | Used for | Identifier | License |
|---|---|---|---|
| 3k PBMCs, 10x Genomics (2,700 cells) | clustering, denoising | [10x dataset page](https://www.10xgenomics.com/datasets/3-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0) | CC BY 4.0 |
| Human pancreas, scIB task (316 MB file) | label transfer, batch correction | doi:10.6084/m9.figshare.12420968 | CC BY 4.0 |
| Norman 2019 Perturb-seq, scPerturb (699 MB file) | perturbation tasks | doi:10.5281/zenodo.13350497 | CC BY 4.0 |

All data are public and third-party; none is stored in Git. `pixi run download` fetches the files listed in `metadata/sources.tsv`, verifies their checksums and makes them read-only.

## Reproduce the results

Requirements: [Pixi](https://pixi.prefix.dev/latest/) and an internet connection, on Linux or macOS (on Windows use WSL2).

```bash
git clone https://github.com/LFD-byte/scPCALinBench.git && cd scPCALinBench
pixi run reproduce
```

`pixi run reproduce` installs the exact software versions in `pixi.lock`, downloads and verifies the raw data, runs the Snakemake workflow and renders the Quarto report `reports/scpcalinbench-report.html`. So far it covers clustering, label transfer and batch correction (PBMC 3k and pancreas data) perturbation strength, detection and prediction (Norman 2019) and denoising (PBMC 3k); hardware and run time will be measured as tasks are added. Folder guide: `docs/structure.md`.

## Licenses

Code: MIT (`LICENSE`). Report text and figures: CC BY 4.0. Third-party data keep the licenses listed above.

## Contact

Questions and problems: open an issue on GitHub.
