"""Perturbation prediction: the linear baseline of Ahlmann-Eltze, Huber and
Anders (2025), on unseen single and double perturbations.

Reads   data/processed/<dataset>/lognorm.h5ad
Writes  metrics rows: Pearson correlation and RMSE between the predicted and the
        observed expression change, averaged over held-out perturbations. The
        `subset` column says which: `singles` or `doubles`.

Expression change of a perturbation: mean log-normalised expression of its
cells minus that of the control cells, over the `n_top_genes` most variable
genes plus the measured target genes. Evaluation uses the most variable genes
only, leaving out the perturbation's own target genes.

Singles, `cv_folds`-fold cross-validation over the single-gene perturbations:
  no_change    predicts no change (RMSE only: a constant has no correlation)
  mean_train   the mean change of the training perturbations
  pca_ridge    change = G W G[target] + mean; G = the first n principal
               components of the genes in the training changes; W by ridge
               regression with penalty `ridge` (the paper's linear model)
Doubles, trained on all single perturbations:
  no_change, additive (the two observed single changes added), and
  pca_ridge with the two targets' embeddings added: G W (G[a] + G[b]) + mean
"""

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import scipy.sparse as sp
from sklearn.model_selection import KFold

from sclinbench import load_config, metric_rows, targets, top_variable_genes, write_metrics


def fit_ridge(Y, embedding, n_components, penalty):
    """The linear model on training changes Y (genes x perturbations):
    returns a function from a perturbation's gene-embedding row to a predicted change."""
    mean = Y.mean(axis=1)
    U, s, _ = np.linalg.svd(Y - mean[:, None], full_matrices=False)
    G = U[:, :n_components]
    P = embedding(G)                                  # perturbations x components
    eye = np.eye(G.shape[1])
    W = np.linalg.solve(G.T @ G + penalty * eye, G.T @ (Y - mean[:, None]) @ P) @ np.linalg.inv(P.T @ P + penalty * eye)
    return lambda rows: G @ W @ rows(G) + mean


def score(predicted, observed, genes):
    """Pearson correlation and RMSE over the evaluation genes."""
    p, o = predicted[genes], observed[genes]
    values = {"rmse": float(np.sqrt(np.mean((p - o) ** 2)))}
    if np.std(p) > 0:
        values["pearson_delta"] = float(np.corrcoef(p, o)[0, 1])
    return values


def average(per_pert):
    names = {name for v in per_pert for name in v}
    return {name: np.nanmean([v.get(name, np.nan) for v in per_pert]) for name in sorted(names)} | {
        "n_perturbations": len(per_pert)}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--lognorm", required=True, type=Path)
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--n-top-genes", required=True, type=int)
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--metrics", required=True, type=Path)
    args = parser.parse_args()

    config = load_config(args.config)
    task = config["tasks"]["perturbation_prediction"]
    settings = config["datasets"][args.dataset]
    adata = ad.read_h5ad(args.lognorm)
    genes = list(adata.var_names)
    counts = adata.obs["perturbation"].value_counts()
    named = {p: targets(p, settings["control"], settings["separator"]) for p in counts.index}
    measured = lambda p: all(g in adata.var_names for g in named[p])
    singles = sorted(p for p in counts.index if len(named[p]) == 1 and counts[p] >= task["min_cells"] and measured(p))
    doubles = sorted(p for p in counts.index if len(named[p]) == 2 and counts[p] >= task["min_cells"]
                     and all(g in singles for g in named[p]))

    # genes: the most variable ones (evaluated) plus the measured targets
    hvg = top_variable_genes(adata.X, args.n_top_genes)
    target_genes = sorted({g for p in singles for g in named[p]})
    columns = np.unique(np.r_[hvg, [genes.index(g) for g in target_genes]])
    position = {genes[c]: i for i, c in enumerate(columns)}
    evaluated = np.isin(columns, hvg)

    # mean expression of every group over these genes, minus the controls
    groups = [settings["control"]] + singles + doubles
    label = adata.obs["perturbation"].to_numpy()
    member = sp.csr_matrix(np.stack([label == g for g in groups]).astype(np.float32))
    means = (member @ adata.X[:, columns]).toarray() / member.sum(axis=1)
    change = {g: np.asarray(means[i] - means[0]).ravel() for i, g in enumerate(groups)}
    print(f"{len(singles)} singles and {len(doubles)} doubles with at least {task['min_cells']} cells; "
          f"{len(columns)} genes, {evaluated.sum()} evaluated", flush=True)

    def eval_genes(p):
        return evaluated & ~np.isin(np.arange(len(columns)), [position[g] for g in named[p]])

    rows = []
    for n_pcs in config["n_pcs"]:
        # singles: cross-validation over perturbations
        for seed in config["seeds"]:
            results = {"no_change": [], "mean_train": [], "pca_ridge": []}
            split = KFold(n_splits=task["cv_folds"], shuffle=True, random_state=seed)
            for train, test in split.split(singles):
                train = [singles[i] for i in train]
                Y = np.stack([change[p] for p in train], axis=1)
                rows_of = lambda G, ps: np.stack([G[position[named[p][0]]] for p in ps])
                model = fit_ridge(Y, lambda G: rows_of(G, train), min(n_pcs, len(train) - 1), task["ridge"])
                mean = Y.mean(axis=1)
                for i in test:
                    p = singles[i]
                    gene_rows = eval_genes(p)
                    predictions = {"no_change": np.zeros(len(columns)), "mean_train": mean,
                                   "pca_ridge": model(lambda G: G[position[named[p][0]]])}
                    for method, predicted in predictions.items():
                        results[method].append(score(predicted, change[p], gene_rows))
            for method, per_pert in results.items():
                kind = "baseline" if method == "pca_ridge" else "control"
                rows += metric_rows("perturbation_prediction", args.dataset, method, kind, args.n_top_genes, n_pcs,
                                    seed, average(per_pert), subset="singles")
        # doubles: no random step, trained on all singles
        if doubles:
            Y = np.stack([change[p] for p in singles], axis=1)
            model = fit_ridge(Y, lambda G: np.stack([G[position[named[p][0]]] for p in singles]),
                              min(n_pcs, len(singles) - 1), task["ridge"])
            results = {"no_change": [], "additive": [], "pca_ridge": []}
            for p in doubles:
                a, b = named[p]
                gene_rows = eval_genes(p)
                predictions = {"no_change": np.zeros(len(columns)), "additive": change[a] + change[b],
                               "pca_ridge": model(lambda G: G[position[a]] + G[position[b]])}
                for method, predicted in predictions.items():
                    results[method].append(score(predicted, change[p], gene_rows))
            for method, per_pert in results.items():
                kind = "baseline" if method == "pca_ridge" else "control"
                rows += metric_rows("perturbation_prediction", args.dataset, method, kind, args.n_top_genes, n_pcs, 0,
                                    average(per_pert), subset="doubles")
        print(f"{n_pcs} PCs: done", flush=True)
    write_metrics(rows, args.metrics)


if __name__ == "__main__":
    main()
