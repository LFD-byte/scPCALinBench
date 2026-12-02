"""Batch correction baselines: linear corrections of the PCs.

Reads   data/processed/<dataset>/hvg<n>/pca.h5ad (needs `label` and `batch`)
Writes  metrics rows for three embeddings:
        uncorrected       the PCs as they are (the control)
        pca_regress       batch means removed from every PC (linear regression on batch)
        pca_cluster_linear  the same regression within soft clusters that favour mixed
                          batches, repeated: the Harmony idea written out in NumPy

Metrics, all on the first n PCs of the (corrected) embedding:
        batch_entropy   mixing of batches among each cell's neighbours (higher = better mixed)
        label_purity    share of a cell's neighbours with its own cell type (higher = better kept)
        ari_kmeans      agreement of k-means clusters with the cell types
"""

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score

from sclinbench import batch_entropy, label_purity, load_config, metric_rows, neighbours, write_metrics


def regress_batch(Z, batch):
    """Remove the batch means from every PC and add back the overall mean."""
    corrected = Z.copy()
    for b in np.unique(batch):
        corrected[batch == b] -= Z[batch == b].mean(axis=0)
    return corrected + Z.mean(axis=0)


def unit(A):
    """Scale every row to length 1 (cosine geometry)."""
    return A / np.linalg.norm(A, axis=1, keepdims=True)


def cluster_linear(Z, batch, settings, seed):
    """The Harmony idea in NumPy (Korsunsky et al. 2019), kept short.

    Repeat: (1) assign every cell softly to clusters, favouring clusters in
    which the batches are mixed; (2) within each cluster, fit a ridge
    regression of the PCs on batch and subtract the batch terms.
    Returns the corrected PCs."""
    n_cells, n_clusters = len(Z), settings["n_clusters"]
    codes = np.unique(batch, return_inverse=True)[1]
    one_hot = np.eye(codes.max() + 1)[codes]                  # cells x batches
    share = one_hot.mean(axis=0)                              # share of each batch
    design = np.hstack([np.ones((n_cells, 1)), one_hot])      # intercept + batch
    penalty = settings["ridge"] * np.eye(design.shape[1])
    penalty[0, 0] = 0                                         # the intercept is not shrunk

    corrected, R = Z.copy(), None
    centres = unit(KMeans(n_clusters=n_clusters, n_init=1, random_state=seed).fit(unit(Z)).cluster_centers_)
    for _ in range(settings["n_iter"]):
        cells = unit(corrected)
        for _ in range(settings["n_inner"]):
            # (1) soft assignment: close to the centre, and to clusters short of the cell's batch
            new = np.exp(-2 * (1 - cells @ centres.T) / settings["sigma"])
            if R is not None:
                observed = R.T @ one_hot                      # clusters x batches
                expected = np.outer(R.sum(axis=0), share)
                new *= (((expected + 1) / (observed + 1)) ** settings["theta"])[:, codes].T
            new /= new.sum(axis=1, keepdims=True)
            settled = R is not None and np.abs(new - R).max() < 1e-3
            R = new
            centres = unit(R.T @ cells)
            if settled:
                break
        # (2) one weighted ridge regression per cluster, always from the uncorrected PCs
        corrected = Z.copy()
        for k in range(n_clusters):
            weight = R[:, [k]]
            coefficients = np.linalg.solve(design.T @ (design * weight) + penalty, design.T @ (Z * weight))
            coefficients[0] = 0                               # keep the cluster where it is
            corrected -= weight * (design @ coefficients)
    return corrected


def evaluate(embedding, batch, label, k, seed):
    knn = neighbours(embedding, k)
    clusters = KMeans(n_clusters=len(np.unique(label)), n_init=10, random_state=seed).fit_predict(embedding)
    return {"batch_entropy": batch_entropy(knn, batch), "label_purity": label_purity(knn, label),
            "ari_kmeans": adjusted_rand_score(label, clusters)}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--pca", required=True, type=Path)
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--n-top-genes", required=True, type=int)
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--metrics", required=True, type=Path)
    args = parser.parse_args()

    config = load_config(args.config)
    task = config["tasks"]["batch_correction"]
    adata = ad.read_h5ad(args.pca)
    label, batch = adata.obs["label"].to_numpy(), adata.obs["batch"].to_numpy()

    rows = []
    for n_pcs in config["n_pcs"]:
        Z = adata.obsm["X_pca"][:, :n_pcs].astype(np.float64)
        for seed in config["seeds"]:
            embeddings = {
                ("uncorrected", "control"): Z,
                ("pca_regress", "baseline"): regress_batch(Z, batch),
                ("pca_cluster_linear", "baseline"): cluster_linear(Z, batch, task, seed),
            }
            for (method, kind), embedding in embeddings.items():
                values = evaluate(embedding, batch, label, task["knn_k"], seed)
                rows += metric_rows("batch_correction", args.dataset, method, kind, args.n_top_genes, n_pcs, seed, values)
        print(f"{n_pcs} PCs: done", flush=True)
    write_metrics(rows, args.metrics)


if __name__ == "__main__":
    main()
