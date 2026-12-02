"""Clustering reference: Scanpy's kNN graph and Leiden on the same PCs.

Reads   the same files as scripts/cluster.py
Writes  metrics rows in the same format, for two versions of Leiden:
        scanpy_leiden          Scanpy's default resolution (`leiden_resolution`);
                               Leiden chooses the number of clusters itself
        scanpy_leiden_matched  the resolution searched so that the number of
                               clusters is as close as possible to the number
                               given to the baselines

The matched version compares the methods at the same number of clusters: the
adjusted Rand index penalises splitting a cell type into many clusters, so a
comparison at different numbers of clusters says more about that number than
about the method. The resolution found is written as the metric `resolution`.
"""

import argparse
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import scanpy as sc

from cluster import embeddings, score
from sclinbench import load_config, metric_rows, write_metrics


def leiden(adata, resolution, seed):
    sc.tl.leiden(adata, resolution=resolution, flavor="igraph", n_iterations=2, directed=False, random_state=seed)
    return adata.obs["leiden"].to_numpy()


def leiden_matched(adata, k, seed, search):
    """Bisect the resolution (on a log scale) until Leiden gives k clusters,
    or the closest number found within `max_steps` tries."""
    low, high = search["low"], search["high"]
    best = None
    for _ in range(search["max_steps"]):
        resolution = float(np.sqrt(low * high))
        clusters = leiden(adata, resolution, seed)
        n = len(np.unique(clusters))
        if best is None or abs(n - k) < abs(best[2] - k):
            best = (clusters, resolution, n)
        if n == k:
            break
        low, high = (resolution, high) if n < k else (low, resolution)
    return best[0], best[1]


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
                # a cells-only AnnData holding just the n_pcs PCs to build the kNN graph from
                graph = ad.AnnData(obs={"cell": np.arange(len(Z)).astype(str)})
                graph.obsm["X_emb"] = Z
                with warnings.catch_warnings():
                    # Scanpy 1.13 announces a new name for `use_rep`; the old one still works there
                    warnings.simplefilter("ignore", FutureWarning)
                    sc.pp.neighbors(graph, n_neighbors=task["n_neighbors"], use_rep="X_emb", random_state=seed)
                default = leiden(graph, task["leiden_resolution"], seed)
                matched, resolution = leiden_matched(graph, k, seed, task["resolution_search"])
                results = {"scanpy_leiden": (default, task["leiden_resolution"]),
                           "scanpy_leiden_matched": (matched, resolution)}
                for method, (clusters, res) in results.items():
                    values = score(Z, clusters, label, seed) | {"resolution": res}
                    rows += metric_rows("clustering", args.dataset, method, "reference", args.n_top_genes, n_pcs,
                                        seed, values, subset=space)
        print(f"{space}: done", flush=True)
    write_metrics(rows, args.metrics)


if __name__ == "__main__":
    main()
