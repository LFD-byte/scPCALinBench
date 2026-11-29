# Decision log

- 2026-11-29: scope of release `v1.0.0` is seven tasks (clustering, label transfer, batch
  correction, perturbation detection, perturbation strength, perturbation prediction,
  denoising). Trajectory, differential abundance, spatial domains, scATAC and multi-omics
  come later, because each needs further datasets.
- 2026-11-29: deep-learning models are not retrained. Their scores are quoted from the
  published benchmarks and labelled as quoted.
- 2026-11-29: project built from the CBIO7501 template. Snakemake only; no Nextflow version.
- 2026-11-29: only the data sources named under `sources` in `config/config.yaml` are
  downloaded, so the Reproduce check does not fetch the large datasets before a task uses
  them. `metadata/sources.tsv` lists every source, enabled or planned.
- 2026-11-29: first workflow slice is clustering on PBMC 3k (PCA, then k-means), scored with
  the silhouette width and run at several numbers of PCs. Still to do for this task: the
  comparison with the reference tool (Scanpy: kNN graph and Leiden) by adjusted Rand index.
- 2026-11-29: highly variable genes are the genes with the largest variance of the
  log-normalised values. This is the simplest choice; revisit it (Seurat-style dispersion)
  when the baseline is compared with Scanpy.
- 2026-11-29: PCA uses the exact SVD, which has no random start. Large datasets will need
  the randomized solver with a fixed seed.
