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
- 2026-12-02: the seven tasks are built in three stages, one branch and pull request each:
  the pancreas tasks (clustering, label transfer, batch correction), the perturbation tasks
  (Norman 2019), then denoising.
- 2026-12-02: "reference tool" means a tool that runs in the Python environment: Scanpy
  (kNN graph and Leiden, `ingest`, ComBat) and harmonypy. Seurat, Symphony, ALRA and
  Mixscape are R packages and are not run; their tasks are scored against annotated cell
  types or held-out values instead. Adding R would allow a direct comparison at the price of
  a second language in the environment and in the Reproduce check.
- 2026-12-02: clustering is scored against the annotated cell types of the pancreas data.
  The baselines are given the number of annotated cell types; Leiden chooses the number of
  clusters itself at Scanpy's default resolution. PBMC 3k has no annotation, so it is scored
  with the silhouette width only.
- 2026-12-02: label transfer holds out one sequencing technology at a time as the query.
  Variable genes, scaling, PCA and classifier are learned from the reference only.
- 2026-12-02: the batch-correction metrics are written out in `scripts/sclinbench.py`
  (batch entropy and label purity among nearest neighbours, ARI of k-means clusters) rather
  than taken from the scib package, to keep the environment small. Batch entropy cannot
  reach 1 when the technologies differ in size or in cell-type composition.
- 2026-12-02: the batch-correction baselines are a regression on batch for every PC
  (`pca_regress`) and a short NumPy version of the Harmony algorithm (`pca_cluster_linear`:
  soft clusters that favour mixed batches, then a ridge regression on batch within each
  cluster, with Harmony's default sigma, theta and ridge). A first version with hard k-means
  clusters left batch-specific clusters uncorrected on simulated data and was dropped.
- 2026-12-02: Scanpy `ingest` runs with one seed (`ingest_seeds`), because every run builds
  a new neighbour index and the task already repeats over all query technologies.
- 2026-12-02: every task runs at each combination of 1,000, 2,000 and 4,000 variable genes
  and 10, 20, 30 and 50 PCs, with five seeds for the steps that start from random values.
  The headline numbers are 2,000 genes and 30 PCs, chosen before any real result was seen.
- 2026-12-02: baselines and reference tools use the same variable genes (largest variance
  of the log-normalised values) and the same PCs where the tool takes PCs as input, so that
  a difference in the scores comes from the method after the PCA.
- 2026-12-02: processed data are `.h5ad` files. The scripts read `config/config.yaml`
  themselves, and the file is an input of every workflow rule, so a changed setting reruns
  the steps that read it.
- 2026-12-02: PCA uses the exact covariance solver of scikit-learn, which has no random
  start. This replaces the note of 2026-11-29 about a randomized solver.
- 2026-12-02: the code of this stage was developed and tested on simulated data, because
  the data hosts could not be reached from the development workspace. All reported numbers
  come from `pixi run reproduce` on the real data.
- 2026-12-02: first real-data run (11 min 24 s on the author's Mac): Leiden at Scanpy's
  default resolution made about 49 clusters for 14 cell types, and the ARI and NMI ranked the
  methods in opposite order. Clustering is therefore also compared at equal numbers of
  clusters: `scanpy_leiden_matched` searches the resolution (bisection on a log scale) that
  gives the baselines' number of clusters. The default-resolution run is kept as published
  default behaviour. Leiden never joins parts of the kNN graph that are not connected, so
  when the graph falls apart (for example by technology) no resolution reaches the target;
  the search then keeps the closest number, which is reported as `n_clusters`.
- 2026-12-02: on the pancreas data, clustering of the uncorrected PCs partly separates the
  sequencing technologies. Datasets with batches are now clustered twice: on the PCs as they
  are and on the PCs corrected by the batch-correction baseline (`scripts/correct.py`,
  first seed, all 50 PCs corrected at once; a task using n PCs takes the first n columns).
  The correction used is the PCA + linear one, so the whole clustering pipeline stays within
  the baseline family; Harmony is not used here.
- 2026-12-02: ComBat (Scanpy) warns of a division by zero for genes without variance within
  a batch. Its output is used as it is.
- 2026-12-02: figshare.com/ndownloader answers scripts with a firewall challenge (HTTP 202,
  no file). The pancreas data are downloaded from ndownloader.figshare.com, the address that
  the figshare API gives for the file; size and md5 match the published values.
- 2026-12-03: stage 2 uses the Norman et al. 2019 CRISPR activation screen as harmonised
  by scPerturb. At most 200 cells per perturbation and 3,000 control cells are kept (seeded,
  `scripts/prepare.py`) to bound memory on a laptop; `scale` now works in place for the same
  reason (same arithmetic, same results). The labels are read as `<gene>` for a single and
  `<gene>_<gene>` for a double perturbation (`separator` in config/config.yaml); this naming
  is assumed from scPerturb and is checked by the scripts, which count the targets found
  among the measured genes.
- 2026-12-03: perturbation strength is the E-distance (scPerturb's definition, squared
  Euclidean distance, unbiased within-group term) in closed form. The question asked of PCA
  is whether the E-distance on the first n PCs ranks perturbations as the E-distance on all
  selected genes does (Spearman correlation). scperturb's own function on the same PCs is
  run as a check of the implementation.
- 2026-12-03: perturbation detection follows Mixscape in PCA space (local control from the
  20 nearest control cells, LDA with out-of-fold scores, two-component Gaussian mixture).
  Mixscape (R) is not run. Validation without labels: the target gene's own term is removed
  from the PCs, and the score is then checked against the target gene's expression
  (AUROC for "above the 95th percentile of controls"). A null in which control cells pose
  as guide cells must give a separability near 0.5.
- 2026-12-03: perturbation prediction uses the linear model of Ahlmann-Eltze et al. 2025
  (PCA embedding of genes from the training changes, ridge regression). Unseen singles by
  5-fold cross-validation over perturbations, against no change and the mean training
  change; doubles from a model trained on all singles (targets' embeddings added), against
  no change and the sum of the two observed single changes. Deep-learning models are not
  run. The evaluation leaves out the perturbation's own targets.
- 2026-12-03: the stage-2 code was tested on a simulated CRISPR activation screen. There
  the closed-form E-distance and scperturb's agreed to a relative difference of at most
  5e-6 (float32 PCs), and the null detection gave a separability of 0.50.
- 2026-12-03: stage-2 results on the real Norman screen (11 min 11 s for the whole workflow):
  236 perturbations with at least 50 cells (102 singles, 129 doubles), so the label format
  assumed above holds. The stage-1 metrics were identical to the previous run (4,308 rows),
  which confirms that the in-place `scale` changed no number.
- 2026-12-03: denoising is scored by hiding 10% of the non-zero log-normalised values of
  PBMC 3k and recovering them, five random maskings. Values are hidden in the log-normalised
  matrix rather than in the counts, so the library sizes are not recomputed after masking;
  this is a simplification. The variable genes are chosen after masking. Baselines: rank-k
  reconstruction of the centred matrix (PCA) and ALRA's steps in NumPy (uncentred SVD,
  per-gene threshold at the 0.001 quantile, rescaling, observed values put back). ALRA
  itself (R) is not run; its rank is swept over the grid of PCs instead of chosen
  automatically.
- 2026-12-03: first complete run of all seven tasks (56 steps, 13 min 14 s on the author's
  MacBook Pro, 4 cores). It reran every step because config/config.yaml changed, and the
  5,544 metric rows of the six earlier tasks were identical to the previous run. Denoising:
  the plain low-rank reconstruction recovers hidden values best by correlation (0.70 at rank
  30), the ALRA steps by error (RMSE 0.87 against 1.37), and both are best at the smallest
  rank tried (10). ALRA's thresholding kept only about a fifth of the true zeros below the
  tolerance here, well short of what its authors report; whether this comes from the
  simplified masking, the rank not being chosen automatically, or the implementation has not
  been checked.
- 2026-12-03: shuffled-label checks on the real pancreas data (2,000 genes, 30 PCs, seed 0):
  the ARI of k-means and Gaussian-mixture clusters against shuffled cell-type labels was at
  most 0.0013 in absolute value (against 0.30 to 0.50 with the true labels), and logistic
  regression trained on shuffled reference labels reached a macro-F1 of 0.05 against 0.77.
  Run as a one-off check in the development workspace (cloud, other library builds than
  pixi.lock), where the macro-F1 of some query technologies differed from the pipeline's by
  up to 0.03: exact numbers are tied to the locked environment.
- 2026-12-03: ALRA's low share of zeros kept was investigated on the real PBMC 3k data
  (seed 0). The NumPy steps match the authors' code as wrapped in SeuratWrappers (threshold,
  rescaling, negatives, restoring observed values). Running ALRA on all genes instead of the
  2,000 variable ones, or at its own automatic rank (22 on the variable genes, 26 on all
  genes), changed little. The cause is the metric: 72% of the entries of the variable genes
  are zero, nearly all of them dropouts that ALRA is meant to fill. On likely biological
  zeros (a gene detected in under 1% of a k-means cluster's cells and in at least 30% of
  another's; 0.7% of all zeros), ALRA kept 92% at rank 30 against 79% for the plain low-rank
  reconstruction (means over the five maskings of the pipeline). `biological_zeros_kept` is
  now reported next to `zeros_kept`.

- 2026-12-06: the container image is built and published by a GitHub Actions workflow
  (`Container`) rather than on the author's Mac: GitHub's machines are linux/amd64, the
  platform the image targets, so no emulation is needed. Before publishing, the workflow
  reruns the whole analysis inside the image, so the image is tested, not just built.
  Images are published for release tags only; pull requests that change the recipe or the
  environment build and test it without publishing.
- 2026-12-07: the downloads became the first steps of the Snakemake workflow, one job per
  source (`download_<source>`, `scripts/download_data.py --source`), instead of a separate
  task that ran before it. On GitHub's machines `pixi run reproduce` took 12 min, of which
  about 5 min was the Norman 2019 file (699 MB from Zenodo) and 7 min the workflow; now the
  pancreas and PBMC steps run while that file downloads. The checks are unchanged (provider
  md5, sha256 of every file, read-only), and `pixi run download` still fetches everything
  without running the analysis. The download jobs have no inputs, so editing metadata/
  does not start a new download.
