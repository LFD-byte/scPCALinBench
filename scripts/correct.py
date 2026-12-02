"""Batch-corrected PCs for the tasks that work on corrected data (clustering).

Reads   data/processed/<dataset>/hvg<n>/pca.h5ad (needs `batch`)
Writes  data/processed/<dataset>/hvg<n>/pca_corrected.h5ad: the same file with
        obsm['X_pca'] replaced by the corrected PCs.

The correction is the PCA + linear baseline of the batch-correction task
(`cluster_linear` in scripts/batch_correct.py, settings under
tasks.batch_correction in config/config.yaml), applied once to all computed PCs
with the first seed. A task that uses n PCs takes the first n corrected columns.
"""

import argparse
from pathlib import Path

import anndata as ad
import numpy as np

from batch_correct import cluster_linear
from sclinbench import load_config


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--pca", required=True, type=Path)
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()

    config = load_config(args.config)
    adata = ad.read_h5ad(args.pca)
    if "batch" not in adata.obs:
        raise SystemExit(f"{args.pca}: no `batch` annotation, so there is nothing to correct")
    Z = adata.obsm["X_pca"].astype(np.float64)
    corrected = cluster_linear(Z, adata.obs["batch"].to_numpy(), config["tasks"]["batch_correction"],
                               config["seeds"][0])
    adata.obsm["X_pca"] = corrected.astype(np.float32)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(args.out)
    print(f"corrected {Z.shape[1]} PCs of {Z.shape[0]} cells across {adata.obs['batch'].nunique()} batches")


if __name__ == "__main__":
    main()
