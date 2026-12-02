"""Clustering baselines: k-means and a Gaussian mixture on the first PCs.

Reads   data/processed/<dataset>/hvg<n>/pca.h5ad
Writes  metrics rows: adjusted Rand index (ari) and normalised mutual
        information (nmi) against the annotated cell types when the dataset
        has them, and the silhouette width.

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


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--pca", required=True, type=Path)
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--n-top-genes", required=True, type=int)
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--metrics", required=True, type=Path)
    args = parser.parse_args()

    config = load_config(args.config)
    task = config["tasks"]["clustering"]
    adata = ad.read_h5ad(args.pca)
    label = adata.obs["label"].to_numpy() if "label" in adata.obs else None
    k = len(np.unique(label)) if label is not None else task["n_clusters_unlabelled"]

    rows = []
    for n_pcs in config["n_pcs"]:
        Z = adata.obsm["X_pca"][:, :n_pcs].astype(np.float64)
        for seed in config["seeds"]:
            fits = {
                "pca_kmeans": KMeans(n_clusters=k, n_init=10, random_state=seed).fit_predict(Z),
                "pca_gmm": GaussianMixture(n_components=k, covariance_type="full", reg_covar=1e-4,
                                           random_state=seed).fit_predict(Z),
            }
            for method, clusters in fits.items():
                values = {"n_clusters": len(np.unique(clusters))}
                if values["n_clusters"] > 1:  # the silhouette needs at least two clusters
                    values["silhouette"] = silhouette_score(Z, clusters, sample_size=min(5000, len(Z)),
                                                            random_state=seed)
                if label is not None:
                    values["ari"] = adjusted_rand_score(label, clusters)
                    values["nmi"] = normalized_mutual_info_score(label, clusters)
                rows += metric_rows("clustering", args.dataset, method, "baseline", args.n_top_genes, n_pcs, seed, values)
    write_metrics(rows, args.metrics)


if __name__ == "__main__":
    main()
