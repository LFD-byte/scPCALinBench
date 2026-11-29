# scPCALinBench

**How far do PCA and a linear model go in single-cell analysis?** A reproducible benchmark that re-implements standard single-cell tasks as "PCA + linear model" baselines and compares each with its published reference tool.

**Author:** Huifa Li (ORCID [0009-0009-5806-385X](https://orcid.org/0009-0009-5806-385X)) · CBIO7501 capstone proposal, 2026-11-29 · project skeleton and first task (clustering) in place

## Project description

New single-cell methods are increasingly deep-learning or foundation models. Yet many widely used tools are, at their core, PCA followed by a linear model, and recent benchmarks report that such baselines can match or beat deep models, for example in perturbation prediction (Ahlmann-Eltze et al., *Nat Methods* 2025, doi:10.1038/s41592-025-02772-6). scPCALinBench implements each task below as a short, readable Python baseline (NumPy, scikit-learn, AnnData), runs them in one workflow, and scores each against its reference tool.

| Task | PCA + linear recipe | Reference tool |
|---|---|---|
| Clustering | PCA → k-means / GMM, or kNN graph → Leiden | Scanpy, Seurat, SC3 |
| Label transfer | project query into reference PCA → logistic regression / kNN | Seurat, Symphony |
| Batch correction | per-cluster linear correction of PCs | Harmony, ComBat |
| Perturbation detection | subtract control neighbours in PCA space → LDA | Mixscape |
| Perturbation strength | E-distance to control in PCA space | scPerturb |
| Perturbation prediction | PCA embeddings of genes and perturbations → ridge | Ahlmann-Eltze baseline |
| Denoising | low-rank SVD reconstruction | ALRA |

These seven tasks form release `v1.0.0`. Trajectory (Slingshot), differential abundance (Milo), spatial domains (BANKSY), scATAC LSI (Signac) and multi-omics (MOFA+) follow later.

## Scientific question

Across standard single-cell tasks, how much of the performance of specialised and deep-learning tools is already reached by PCA followed by a linear model? For each task: does the baseline reproduce its reference tool on the same data, how sensitive is it to the number of PCs and variable genes, and where does it clearly fail? Deep models are not retrained; their scores are quoted from the cited benchmarks and labelled as such.

## GitHub repo

<https://github.com/LFD-byte/scPCALinBench> (public: only code and metadata for public data).

## Data and licenses

| Dataset | Used for | Identifier | License |
|---|---|---|---|
| 3k PBMCs (10x Genomics; 2,700 cells) | clustering, denoising | 10xgenomics.com/datasets, `pbmc3k` | CC BY 4.0 |
| Human pancreas, scIB integration task (~16k cells) | label transfer, batch correction | doi:10.6084/m9.figshare.12420968 | CC BY 4.0 |
| Norman 2019 Perturb-seq, scPerturb-harmonised (699 MB) | perturbation tasks | doi:10.5281/zenodo.13350497 | CC BY 4.0 |

All data are public and third-party; none is stored in Git. `scripts/download_data.py` (`pixi run download`) fetches each file listed in `metadata/sources.tsv`, checks the provider md5 and the SHA-256 sums in `metadata/checksums.sha256`, and makes the raw files read-only.

## Reproducibility plan (CBIO7501 lessons 02–12)

The CBIO7501 project template layout, with a README per folder and the folder table in `docs/structure.md` (02–03); small commits, pull requests and a tagged release (04); every tool from `pixi.toml` + `pixi.lock`, plus a Docker image built from the lock file (05, 08); a Snakemake workflow with settings in `config/config.yaml` (09); a Quarto report that computes every number and figure at render time (06–07); `LICENSE`, `CITATION.cff`, `CONTRIBUTING.md`, `docs/decisions.md` and the *Reproduce* GitHub Action (11–12). One command, `pixi run reproduce`, rebuilds `results/` and `reports/` from a clean clone. Hardware and run time will be measured once the workflow runs.

**Licenses:** code MIT; report text and figures CC BY 4.0; third-party data keep the licenses above. **Contact:** GitHub issues.
