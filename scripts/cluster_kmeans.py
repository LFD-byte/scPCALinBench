"""Clustering baseline: k-means on the first PCs.

Reads   an .npz file from scripts/pca.py (scores, barcodes)
Writes  the cluster of each cell, and one row of metrics in the format of
        results/metrics.tsv (task, dataset, method, n_pcs, metric, value).
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--pca", required=True, type=Path)
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--n-pcs", type=int, required=True)
    parser.add_argument("--n-clusters", type=int, required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--clusters", required=True, type=Path)
    parser.add_argument("--metrics", required=True, type=Path)
    args = parser.parse_args()

    data = np.load(args.pca)
    if args.n_pcs > data["scores"].shape[1]:
        raise SystemExit(f"asked for {args.n_pcs} PCs, but {args.pca} has {data['scores'].shape[1]}")
    scores = data["scores"][:, : args.n_pcs].astype(np.float64)

    labels = KMeans(n_clusters=args.n_clusters, n_init=10, random_state=args.seed).fit_predict(scores)
    silhouette = silhouette_score(scores, labels)

    args.clusters.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"barcode": data["barcodes"], "cluster": labels}).to_csv(args.clusters, sep="\t", index=False)
    pd.DataFrame([{"task": "clustering", "dataset": args.dataset, "method": "pca_kmeans", "n_pcs": args.n_pcs,
                   "metric": "silhouette", "value": round(float(silhouette), 4)}]
                 ).to_csv(args.metrics, sep="\t", index=False)
    print(f"{args.dataset}: k={args.n_clusters}, {args.n_pcs} PCs, silhouette {silhouette:.3f}")


if __name__ == "__main__":
    main()
