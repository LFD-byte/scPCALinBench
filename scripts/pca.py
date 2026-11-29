"""PCA of a preprocessed expression matrix: the shared first step of every task.

Reads   an .npz file from scripts/preprocess.py (X, barcodes, genes)
Writes  an .npz file with scores (cells x PCs), loadings (PCs x genes), barcodes
        and genes, and a table with the variance explained by each PC.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--expr", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--variance", required=True, type=Path, help="table of explained variance per PC")
    parser.add_argument("--n-components", type=int, required=True)
    args = parser.parse_args()

    data = np.load(args.expr)
    X = data["X"].astype(np.float64)
    n_components = min(args.n_components, min(X.shape) - 1)
    # the exact (full) SVD has no random start, so the result does not depend on a seed
    pca = PCA(n_components=n_components, svd_solver="full").fit(X)
    scores = pca.transform(X)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.out, scores=scores.astype(np.float32), loadings=pca.components_.astype(np.float32),
                        barcodes=data["barcodes"], genes=data["genes"])

    ratio = pca.explained_variance_ratio_
    table = pd.DataFrame({"pc": np.arange(1, n_components + 1),
                          "explained_variance_ratio": ratio,
                          "cumulative": np.cumsum(ratio)})
    args.variance.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.variance, sep="\t", index=False, float_format="%.6f")
    print(f"{n_components} PCs explain {ratio.sum():.1%} of the variance of {X.shape[1]} genes")


if __name__ == "__main__":
    main()
