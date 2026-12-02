"""Perturbation strength reference: scPerturb's own E-distance (scperturb package).

Reads   data/processed/<dataset>/hvg<n>/pca.h5ad and the table written by
        scripts/perturb_strength.py
Writes  metrics rows: the Spearman correlation of scperturb's E-distance on the
        first n PCs with the E-distance on all selected genes (as for the
        baseline), and the largest relative difference between scperturb's value
        and the closed-form value of the baseline for the same perturbation.

The second metric is a check of the implementation, not a comparison of
methods: both compute the same quantity, so it should be near zero.
"""

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scperturb
from scipy.stats import spearmanr

from perturb_strength import groups
from sclinbench import load_config, metric_rows, write_metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--pca", required=True, type=Path)
    parser.add_argument("--edist", required=True, type=Path, help="table written by scripts/perturb_strength.py")
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--n-top-genes", required=True, type=int)
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--metrics", required=True, type=Path)
    args = parser.parse_args()

    config = load_config(args.config)
    task = config["tasks"]["perturbation_strength"]
    control = config["datasets"][args.dataset]["control"]
    pca = ad.read_h5ad(args.pca)
    kept, is_control = groups(pca.obs, control, task["min_cells"])
    cells = pca.obs["perturbation"].isin(kept).to_numpy() | is_control
    ours = pd.read_csv(args.edist, sep="\t").pivot(index="perturbation", columns="space", values="edist")

    rows = []
    for n in config["n_pcs"]:
        sub = ad.AnnData(obs=pca.obs.loc[cells, ["perturbation"]].astype(str).copy())
        sub.obsm["X_pca"] = pca.obsm["X_pca"][cells, :n].astype(np.float64)
        theirs = scperturb.edist_to_control(sub, obs_key="perturbation", control=control, obsm_key="X_pca",
                                            dist="sqeuclidean", sample_correct=True, n_jobs=1, verbose=False)
        theirs = theirs.iloc[:, 0].reindex(ours.index)
        relative = (theirs - ours[f"pcs{n}"]).abs() / ours[f"pcs{n}"].abs()
        values = {"spearman_vs_genes": spearmanr(theirs, ours["genes"]).statistic,
                  "max_rel_diff_vs_baseline": relative.max(), "n_perturbations": len(ours)}
        rows += metric_rows("perturbation_strength", args.dataset, "scperturb_edist", "reference", args.n_top_genes,
                            n, 0, values)
        print(f"{n} PCs: largest relative difference to the baseline {relative.max():.2e}", flush=True)
    write_metrics(rows, args.metrics)


if __name__ == "__main__":
    main()
