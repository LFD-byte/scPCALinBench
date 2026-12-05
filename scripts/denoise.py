"""Denoising and imputation by low-rank SVD, scored by recovering held-out values.

Reads   data/processed/<dataset>/lognorm.h5ad
Writes  metrics rows, one set per method, rank (n_pcs) and seed.

Design: hide `mask_fraction` of the non-zero log-normalised values of the most
variable genes by setting them to 0, which is what a dropout looks like. Each
method then fills in the matrix, and is scored on the hidden entries against
their true values. The variable genes are chosen on the masked data, so nothing
is learned from the hidden values.

Methods
  no_denoise   the masked matrix as it is (control: every hidden value stays 0)
  pca_lowrank  rank-k reconstruction of the gene-centred masked matrix, the
               first k principal components (the PCA + linear baseline)
  pca_alra     ALRA's steps (Linderman et al. 2022) in NumPy: rank-k SVD of the
               uncentred matrix; per gene, values below the magnitude of its
               `alra_quantile` quantile are set to 0 (taken as true zeros); the
               rest are rescaled to the mean and standard deviation of the gene's
               observed non-zero values; observed non-zero values that came out as
               0 are put back

Metrics, all over the most variable genes
  masked_pearson  correlation between filled-in and true values at hidden entries
  masked_rmse     root mean squared error at hidden entries
  zeros_kept      share of the entries that were 0 before masking that stay
                  below `zero_tolerance`. Most of these zeros are dropouts of
                  expressed genes, which imputation is meant to fill, so a low
                  value is expected and is not a failure.
  biological_zeros_kept  the same, over likely biological zeros only: a gene
                  detected in under `silent_max` of the cells of a cluster while
                  detected in at least `expressed_min` of the cells of another
                  cluster (k-means with `n_clusters` clusters on the first 30 PCs
                  of the unmasked values). This is the zero ALRA is built to keep.
"""

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA

from sclinbench import load_config, metric_rows, top_variable_genes, write_metrics


def lowrank_centred(X, U, s, Vt, mean, k):
    return (U[:, :k] * s[:k]) @ Vt[:k] + mean


def alra(X, U, s, Vt, k, quantile):
    """ALRA's thresholding and rescaling on a rank-k uncentred reconstruction."""
    A = (U[:, :k] * s[:k]) @ Vt[:k]
    threshold = np.abs(np.quantile(A, quantile, axis=0))
    A[A < threshold] = 0
    observed = X > 0
    for g in range(X.shape[1]):
        kept, seen = A[:, g] > 0, observed[:, g]
        if kept.sum() > 1 and seen.sum() > 1:
            sd_a, sd_x = A[kept, g].std(ddof=1), X[seen, g].std(ddof=1)
            if sd_a > 0:
                A[kept, g] = (A[kept, g] - A[kept, g].mean()) * sd_x / sd_a + X[seen, g].mean()
    A[A < 0] = 0
    putback = observed & (A == 0)
    A[putback] = X[putback]
    return A


def biological_zeros(truth, settings, seed):
    """Zeros of genes that are silent in a cluster of cells but expressed in another."""
    scaled = (truth - truth.mean(axis=0)) / (truth.std(axis=0) + 1e-9)
    clusters = KMeans(settings["n_clusters"], n_init=10, random_state=seed).fit_predict(
        PCA(30, random_state=seed).fit_transform(scaled))
    detected = np.stack([(truth[clusters == c] > 0).mean(axis=0) for c in range(settings["n_clusters"])])
    silent = (detected < settings["silent_max"]) & (detected.max(axis=0) >= settings["expressed_min"])
    return silent[clusters] & (truth == 0)


def score(filled, truth, masked, was_zero, bio_zero, tolerance):
    f, t = filled[masked], truth[masked]
    return {"masked_pearson": float(np.corrcoef(f, t)[0, 1]) if np.std(f) > 0 else np.nan,
            "masked_rmse": float(np.sqrt(np.mean((f - t) ** 2))),
            "zeros_kept": float((filled[was_zero] < tolerance).mean()),
            "biological_zeros_kept": float((filled[bio_zero] < tolerance).mean()) if bio_zero.any() else np.nan}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--lognorm", required=True, type=Path)
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--n-top-genes", required=True, type=int)
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--metrics", required=True, type=Path)
    args = parser.parse_args()

    config = load_config(args.config)
    task = config["tasks"]["denoising"]
    adata = ad.read_h5ad(args.lognorm)
    full = adata.X.tocsr()

    rows = []
    for seed in config["seeds"]:
        rng = np.random.default_rng(seed)
        # hide a share of the non-zero values (of all genes), then choose genes on what is left
        masked_all = full.copy()
        hide = rng.random(masked_all.nnz) < task["mask_fraction"]
        masked_all.data[hide] = 0
        genes = top_variable_genes(masked_all, args.n_top_genes)
        mask_matrix = masked_all.copy()
        mask_matrix.data = hide.astype(np.float32)
        hidden = mask_matrix[:, genes].toarray() > 0
        truth = full[:, genes].toarray().astype(np.float64)
        X = masked_all[:, genes].toarray().astype(np.float64)
        was_zero = truth == 0
        bio_zero = biological_zeros(truth, task["biological_zeros"], seed)

        mean = X.mean(axis=0)
        U, s, Vt = np.linalg.svd(X - mean, full_matrices=False)
        Ua, sa, Vta = np.linalg.svd(X, full_matrices=False)
        no_denoise = score(X, truth, hidden, was_zero, bio_zero, task["zero_tolerance"])
        for k in config["n_pcs"]:
            rows += metric_rows("denoising", args.dataset, "no_denoise", "control", args.n_top_genes, k, seed,
                                no_denoise)
            fills = {"pca_lowrank": lowrank_centred(X, U, s, Vt, mean, k),
                     "pca_alra": alra(X, Ua, sa, Vta, k, task["alra_quantile"])}
            for method, filled in fills.items():
                rows += metric_rows("denoising", args.dataset, method, "baseline", args.n_top_genes, k, seed,
                                    score(filled, truth, hidden, was_zero, bio_zero, task["zero_tolerance"]))
        print(f"seed {seed}: {hidden.sum():,} hidden entries in {len(genes)} genes x {X.shape[0]} cells; "
              f"{bio_zero.sum():,} likely biological zeros", flush=True)
    write_metrics(rows, args.metrics)


if __name__ == "__main__":
    main()
