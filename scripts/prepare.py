"""Prepare one dataset: filter, normalise and log-transform the counts.

Reads   the raw dataset named in config/config.yaml (`datasets`)
Writes  data/processed/<dataset>/lognorm.h5ad
        X = log(1 + counts per `target_sum`), all genes that pass the filter;
        cell annotations `label`, `batch`, `perturbation` where the dataset has them.

Run from the project folder:  python scripts/prepare.py --dataset pbmc3k
"""

import argparse
from pathlib import Path

import numpy as np
import scipy.sparse as sp

from sclinbench import load_config, read_dataset


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()

    config = load_config(args.config)
    pre = config["preprocess"]
    settings = config["datasets"][args.dataset]
    adata = read_dataset(settings)
    print(f"read {adata.n_obs} cells x {adata.n_vars} genes; annotations: {list(adata.obs.columns)}")

    # Perturbation screens: keep at most `max_cells_per_group` cells of each
    # perturbation and `max_control_cells` control cells (seeded), to bound memory.
    if "perturbation" in adata.obs and settings.get("max_cells_per_group"):
        rng = np.random.default_rng(config["seeds"][0])
        keep = []
        for label, cells in adata.obs.groupby("perturbation", observed=True).indices.items():
            limit = settings["max_control_cells"] if label == settings["control"] else settings["max_cells_per_group"]
            keep.append(np.sort(rng.choice(cells, size=limit, replace=False)) if len(cells) > limit else cells)
        adata = adata[np.sort(np.concatenate(keep))].copy()
        print(f"after subsampling: {adata.n_obs} cells in {adata.obs['perturbation'].nunique()} groups")

    adata = adata[adata.X.getnnz(axis=1) >= pre["min_genes"]].copy()
    adata = adata[:, adata.X.getnnz(axis=0) >= pre["min_cells"]].copy()
    print(f"after filtering: {adata.n_obs} cells x {adata.n_vars} genes")

    # library-size normalisation, then log(1 + x)
    totals = np.asarray(adata.X.sum(axis=1)).ravel()
    adata.X = sp.csr_matrix(sp.diags(pre["target_sum"] / totals) @ adata.X).log1p().astype(np.float32)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(args.out, compression="gzip")


if __name__ == "__main__":
    main()
