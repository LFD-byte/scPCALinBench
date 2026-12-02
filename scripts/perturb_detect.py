"""Perturbation detection, after Mixscape (Papalexi et al. 2021), in PCA space.

Reads   data/processed/<dataset>/hvg<n>/pca.h5ad and data/processed/<dataset>/lognorm.h5ad
Writes  metrics rows, averaged over the single-gene perturbations with at
        least `min_cells` cells whose target gene was measured.

For each such perturbation:
1. Remove the target gene's own contribution from the PCs, so that nothing
   below can see the target gene directly.
2. Perturbation signature of every cell: its PCs minus the mean PCs of its
   `knn_k` nearest control cells (Mixscape's local control).
3. Linear discriminant analysis between the signatures of the cells with this
   guide and of `n_controls` other control cells; every cell gets an
   out-of-fold score (`cv_folds`-fold cross-validation).
4. A two-component Gaussian mixture on the guide cells' scores splits them
   into responders and non-responders (Mixscape's classification).

Metrics:
  separability_auc     AUROC of the score, guide cells against control cells
  responder_fraction   share of guide cells called responders
  target_auc           among guide cells, AUROC of the score for "target gene
                       expression above the `target_quantile` of control cells":
                       the score never saw the target gene, so this checks the
                       call against the one thing a CRISPR perturbation should change
  target_shift         mean log-normalised target expression, responders minus
                       non-responders

Method `null_controls` (kind control) does the same with control cells posing
as guide cells; its separability should be near 0.5.
"""

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.metrics import roc_auc_score
from sklearn.mixture import GaussianMixture
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.neighbors import NearestNeighbors

from sclinbench import load_config, metric_rows, targets, write_metrics


def without_target(Z, pca, expression, gene, n_pcs, max_value):
    """PCs with the target gene's term removed (scores = centred scaled genes x loadings)."""
    if gene not in pca.var_names:
        return Z
    i = pca.var_names.get_loc(gene)
    x = np.minimum((expression - pca.var["mean"].iloc[i]) / pca.var["std"].iloc[i], max_value)
    return Z - np.outer(x - x.mean(), pca.varm["PCs"][i, :n_pcs])


def signatures(Z, guide, controls, k):
    """Each cell's PCs minus the mean of its k nearest control cells (itself excluded)."""
    index = NearestNeighbors(n_neighbors=k + 1).fit(Z[controls])
    cells = np.concatenate([guide, controls])
    neighbours = index.kneighbors(Z[cells], return_distance=False)
    # a control cell finds itself first; a guide cell drops its farthest neighbour instead
    own = np.r_[np.zeros(len(guide), bool), np.ones(len(controls), bool)]
    neighbours = np.where(own[:, None], neighbours[:, 1:], neighbours[:, :-1])
    return Z[cells] - Z[controls][neighbours].mean(axis=1)


def detect(S, n_guide, seed, folds):
    """Out-of-fold LDA scores (guide cells first), and the responder calls."""
    y = np.r_[np.ones(n_guide, int), np.zeros(len(S) - n_guide, int)]
    split = StratifiedKFold(n_splits=folds, shuffle=True, random_state=seed)
    score = cross_val_predict(LinearDiscriminantAnalysis(), S, y, cv=split, method="decision_function")
    mixture = GaussianMixture(n_components=2, random_state=seed).fit(score[:n_guide, None])
    responder = mixture.predict(score[:n_guide, None]) == np.argmax(mixture.means_.ravel())
    return score, y, responder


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
    task = config["tasks"]["perturbation_detection"]
    settings = config["datasets"][args.dataset]
    pca = ad.read_h5ad(args.pca)
    lognorm = ad.read_h5ad(args.lognorm)
    label = pca.obs["perturbation"].to_numpy()
    control_cells = np.flatnonzero(label == settings["control"])
    counts = pca.obs["perturbation"].value_counts()
    singles = sorted(p for p, n in counts.items() if n >= task["min_cells"]
                     and len(targets(p, settings["control"], settings["separator"])) == 1 and p in lognorm.var_names)
    print(f"{len(singles)} single-gene perturbations with at least {task['min_cells']} cells and a measured target")
    columns = lognorm[:, singles].X.tocsc()
    expression = {gene: columns[:, j].toarray().ravel() for j, gene in enumerate(singles)}

    rows = []
    for n_pcs in config["n_pcs"]:
        Z = pca.obsm["X_pca"][:, :n_pcs].astype(np.float64)
        rngs = {seed: np.random.default_rng(seed) for seed in config["seeds"]}
        results = {(seed, method): [] for seed in config["seeds"] for method in ("pca_lda", "null_controls")}
        for gene in singles:
            guide = np.flatnonzero(label == gene)
            Zg = without_target(Z, pca, expression[gene], gene, n_pcs, config["preprocess"]["max_value"])
            threshold = np.quantile(expression[gene][control_cells], task["target_quantile"])
            for seed, rng in rngs.items():
                others = rng.choice(control_cells, size=min(task["n_controls"], len(control_cells)), replace=False)
                # the null: control cells not used as the comparison group pose as guide cells
                pool = np.setdiff1d(control_cells, others)
                fake = rng.choice(pool, size=min(len(guide), len(pool)), replace=False)
                for method, cells in {"pca_lda": guide, "null_controls": fake}.items():
                    S = signatures(Zg, cells, others, task["knn_k"])
                    score, y, responder = detect(S, len(cells), seed, task["cv_folds"])
                    target = expression[gene][cells]
                    high = target > threshold
                    results[seed, method].append({
                        "separability_auc": roc_auc_score(y, score),
                        "responder_fraction": responder.mean(),
                        "target_shift": (target[responder].mean() - target[~responder].mean()
                                         if 0 < responder.sum() < len(cells) else np.nan),
                        "target_auc": roc_auc_score(high, score[:len(cells)]) if 0 < high.sum() < len(cells)
                        else np.nan})
        for (seed, method), per_gene in results.items():
            mean = {name: np.nanmean([v[name] for v in per_gene]) for name in per_gene[0]}
            mean["n_perturbations"] = len(per_gene)
            kind = "baseline" if method == "pca_lda" else "control"
            rows += metric_rows("perturbation_detection", args.dataset, method, kind, args.n_top_genes, n_pcs,
                                seed, mean)
        print(f"{n_pcs} PCs: done", flush=True)
    write_metrics(rows, args.metrics)


if __name__ == "__main__":
    main()
