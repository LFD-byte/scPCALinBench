"""Clustering baselines: k-means and a Gaussian mixture on the first PCs.

Reads   data/processed/<dataset>/hvg<n>/pca.h5ad, and for datasets with batches
        also pca_corrected.h5ad (scripts/correct.py)
Writes  metrics rows: adjusted Rand index (ari) and normalised mutual
        information (nmi) against the annotated cell types when the dataset
        has them, and the silhouette width. The `subset` column says which
        PCs were clustered: `uncorrected` or `corrected`.

The number of clusters is the number of annotated cell types; datasets
without annotation use `n_clusters_unlabelled` from config/config.yaml.
"""

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score, silhouette_score
from sklearn.mixture import GaussianMixture

from sclinbench import load_config, metric_rows, write_metrics


def score(Z, clusters, label, seed):
    """The metrics of one clustering."""
    values = {"n_clusters": len(np.unique(clusters))}
    if values["n_clusters"] > 1:  # the silhouette needs at least two clusters
        values["silhouette"] = silhouette_score(Z, clusters, sample_size=min(5000, len(Z)), random_state=seed)
    if label is not None:
        values["ari"] = adjusted_rand_score(label, clusters)
        values["nmi"] = normalized_mutual_info_score(label, clusters)
    return values


def embeddings(pca_path, corrected_path):
    """The PCs to cluster, by name, and the cell annotations."""
    adata = ad.read_h5ad(pca_path)
    spaces = {"uncorrected": adata.obsm["X_pca"]}
    if corrected_path:
        spaces["corrected"] = ad.read_h5ad(corrected_path).obsm["X_pca"]
    label = adata.obs["label"].to_numpy() if "label" in adata.obs else None
    return spaces, label


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--pca", required=True, type=Path)
    parser.add_argument("--corrected", type=Path, help="batch-corrected PCs (datasets with batches)")
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--n-top-genes", required=True, type=int)
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--metrics", required=True, type=Path)
    args = parser.parse_args()

    config = load_config(args.config)
    task = config["tasks"]["clustering"]
    spaces, label = embeddings(args.pca, args.corrected)
    k = len(np.unique(label)) if label is not None else task["n_clusters_unlabelled"]

    rows = []
    for space, X in spaces.items():
        for n_pcs in config["n_pcs"]:
            Z = X[:, :n_pcs].astype(np.float64)
            for seed in config["seeds"]:
                fits = {
                    "pca_kmeans": KMeans(n_clusters=k, n_init=10, random_state=seed).fit_predict(Z),
                    "pca_gmm": GaussianMixture(n_components=k, covariance_type="full", reg_covar=1e-4,
                                               random_state=seed).fit_predict(Z),
                }
                for method, clusters in fits.items():
                    rows += metric_rows("clustering", args.dataset, method, "baseline", args.n_top_genes, n_pcs, seed,
                                        score(Z, clusters, label, seed), subset=space)
        print(f"{space}: done", flush=True)
    write_metrics(rows, args.metrics)


if __name__ == "__main__":
    main()
