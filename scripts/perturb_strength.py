"""Perturbation strength: E-distance of every perturbation to the control cells.

Reads   data/processed/<dataset>/hvg<n>/pca.h5ad and data/processed/<dataset>/lognorm.h5ad
Writes  results/perturbation_strength/<dataset>_hvg<n>.edist.tsv: one row per
        perturbation and space (the first n PCs, or all selected genes)
        metrics rows: Spearman correlation, across perturbations, between the
        E-distance on the first n PCs and on all selected genes

The question: does PCA keep the ranking of perturbations by strength that the
full expression of the selected genes gives? The E-distance (scPerturb's
definition, squared Euclidean distance) is computed in closed form
(`edistance` in scripts/sclinbench.py) and has no random step.
"""

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from sclinbench import edistance, load_config, metric_rows, scale, write_metrics


def groups(obs, control, min_cells):
    """Perturbations with at least `min_cells` cells, and the control cells."""
    counts = obs["perturbation"].value_counts()
    kept = sorted(p for p, n in counts.items() if p != control and n >= min_cells)
    return kept, (obs["perturbation"] == control).to_numpy()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--pca", required=True, type=Path)
    parser.add_argument("--lognorm", required=True, type=Path)
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--n-top-genes", required=True, type=int)
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--metrics", required=True, type=Path)
    parser.add_argument("--edist", required=True, type=Path, help="table of E-distances per perturbation")
    args = parser.parse_args()

    config = load_config(args.config)
    task = config["tasks"]["perturbation_strength"]
    control = config["datasets"][args.dataset]["control"]
    pca = ad.read_h5ad(args.pca)
    kept, is_control = groups(pca.obs, control, task["min_cells"])
    label = pca.obs["perturbation"].to_numpy()

    # all selected genes, scaled as for the PCA
    lognorm = ad.read_h5ad(args.lognorm)[:, pca.var_names]
    genes = scale(lognorm.X.toarray(), pca.var["mean"].to_numpy(), pca.var["std"].to_numpy(),
                  config["preprocess"]["max_value"])[0]
    spaces = {"genes": genes} | {f"pcs{n}": pca.obsm["X_pca"][:, :n].astype(np.float64) for n in config["n_pcs"]}

    table = []
    for space, X in spaces.items():
        for p in kept:
            table.append({"perturbation": p, "space": space, "n_cells": int((label == p).sum()),
                          "edist": edistance(X[label == p], X[is_control])})
    table = pd.DataFrame(table)
    args.edist.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.edist, sep="\t", index=False, float_format="%.6g")

    wide = table.pivot(index="perturbation", columns="space", values="edist")
    rows = []
    for n in config["n_pcs"]:
        values = {"spearman_vs_genes": spearmanr(wide[f"pcs{n}"], wide["genes"]).statistic,
                  "n_perturbations": len(wide)}
        rows += metric_rows("perturbation_strength", args.dataset, "pca_edist", "baseline", args.n_top_genes, n, 0,
                            values)
    write_metrics(rows, args.metrics)
    print(f"{len(kept)} perturbations with at least {task['min_cells']} cells; {is_control.sum()} control cells")


if __name__ == "__main__":
    main()
