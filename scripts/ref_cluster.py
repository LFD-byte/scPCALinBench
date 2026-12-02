"""Clustering reference: Scanpy's kNN graph and Leiden on the same PCs.

Reads   data/processed/<dataset>/hvg<n>/pca.h5ad
Writes  metrics rows in the same format as scripts/cluster.py.

Leiden chooses the number of clusters itself (through `leiden_resolution`),
while the baselines are given the number of annotated cell types.
"""

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import scanpy as sc
from sklearn.metrics import adjusted_rand_score, normalized_mutual_info_score, silhouette_score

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

    rows = []
    for n_pcs in config["n_pcs"]:
        Z = adata.obsm["X_pca"][:, :n_pcs].astype(np.float64)
        for seed in config["seeds"]:
            # Scanpy takes the first n_pcs columns of obsm['X_pca']
            sc.pp.neighbors(adata, n_neighbors=task["n_neighbors"], n_pcs=n_pcs, random_state=seed)
            sc.tl.leiden(adata, resolution=task["leiden_resolution"], flavor="igraph", n_iterations=2,
                         directed=False, random_state=seed)
            clusters = adata.obs["leiden"].to_numpy()
            values = {"n_clusters": len(np.unique(clusters))}
            if values["n_clusters"] > 1:
                values["silhouette"] = silhouette_score(Z, clusters, sample_size=min(5000, len(Z)), random_state=seed)
            if label is not None:
                values["ari"] = adjusted_rand_score(label, clusters)
                values["nmi"] = normalized_mutual_info_score(label, clusters)
            rows += metric_rows("clustering", args.dataset, "scanpy_leiden", "reference", args.n_top_genes, n_pcs,
                                seed, values)
    write_metrics(rows, args.metrics)


if __name__ == "__main__":
    main()
