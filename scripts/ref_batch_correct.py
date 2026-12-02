"""Batch correction references: Harmony (harmonypy) and ComBat (Scanpy).

Reads   data/processed/<dataset>/hvg<n>/pca.h5ad and data/processed/<dataset>/lognorm.h5ad
Writes  metrics rows in the same format as scripts/batch_correct.py.

Harmony corrects the first n PCs. ComBat corrects the log-normalised
expression of the selected genes, which is then scaled and reduced by PCA
in the same way as the uncorrected data.
"""

import argparse
from pathlib import Path

import anndata as ad
import harmonypy
import numpy as np
import scanpy as sc

from batch_correct import evaluate
from sclinbench import fit_pca, load_config, metric_rows, scale, write_metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--pca", required=True, type=Path)
    parser.add_argument("--lognorm", required=True, type=Path)
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--n-top-genes", required=True, type=int)
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--metrics", required=True, type=Path)
    args = parser.parse_args()

    config = load_config(args.config)
    task = config["tasks"]["batch_correction"]
    adata = ad.read_h5ad(args.pca)
    label, batch = adata.obs["label"].to_numpy(), adata.obs["batch"].to_numpy()

    # ComBat has no random step: correct once, then PCA as for the uncorrected data
    lognorm = ad.read_h5ad(args.lognorm)[:, adata.var_names]
    expression = ad.AnnData(lognorm.X.toarray(), obs=lognorm.obs[["batch"]].copy())
    sc.pp.combat(expression, "batch")
    X = scale(expression.X, max_value=config["preprocess"]["max_value"])[0]
    combat_Z = fit_pca(X, config["pca"]["n_components"]).transform(X)

    rows = []
    for n_pcs in config["n_pcs"]:
        Z = adata.obsm["X_pca"][:, :n_pcs].astype(np.float64)
        for seed in config["seeds"]:
            harmony = harmonypy.run_harmony(Z, adata.obs, "batch", random_state=seed, verbose=False)
            harmony_Z = np.asarray(harmony.Z_corr, dtype=np.float64)
            if harmony_Z.shape != Z.shape:  # older harmonypy returns PCs x cells
                harmony_Z = harmony_Z.T
            embeddings = {"harmony": harmony_Z, "combat": combat_Z[:, :n_pcs]}
            for method, embedding in embeddings.items():
                values = evaluate(embedding, batch, label, task["knn_k"], seed)
                rows += metric_rows("batch_correction", args.dataset, method, "reference", args.n_top_genes, n_pcs,
                                    seed, values)
        print(f"{n_pcs} PCs: done", flush=True)
    write_metrics(rows, args.metrics)


if __name__ == "__main__":
    main()
