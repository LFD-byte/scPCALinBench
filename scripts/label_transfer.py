"""Label transfer baselines: project query cells into the PCA of a reference,
then classify them with logistic regression or k nearest neighbours.

Reads   data/processed/<dataset>/lognorm.h5ad (needs `label` and `batch`)
Writes  metrics rows: accuracy and macro-F1 on the query cells.

Each batch in turn is the query; all other batches are the reference.
Nothing is learned from the query: the variable genes, the gene means and
standard deviations, the PCA and the classifier all come from the reference.
"""

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, f1_score
from sklearn.neighbors import KNeighborsClassifier

from sclinbench import fit_pca, load_config, metric_rows, scale, top_variable_genes, write_metrics


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--lognorm", required=True, type=Path)
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--n-top-genes", required=True, type=int)
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--metrics", required=True, type=Path)
    args = parser.parse_args()

    config = load_config(args.config)
    task = config["tasks"]["label_transfer"]
    adata = ad.read_h5ad(args.lognorm)
    label, batch = adata.obs["label"].to_numpy(), adata.obs["batch"].to_numpy()

    rows = []
    for query_batch in np.unique(batch):
        query = batch == query_batch
        top = top_variable_genes(adata.X[~query], args.n_top_genes)
        ref_X, mean, std = scale(adata.X[~query][:, top].toarray(), max_value=config["preprocess"]["max_value"])
        query_X = scale(adata.X[query][:, top].toarray(), mean, std, config["preprocess"]["max_value"])[0]
        pca = fit_pca(ref_X, config["pca"]["n_components"])
        ref_Z, query_Z = pca.transform(ref_X), pca.transform(query_X)
        truth = label[query]
        for n_pcs in config["n_pcs"]:
            classifiers = {
                "pca_logreg": LogisticRegression(C=task["logreg_C"], max_iter=2000),
                "pca_knn": KNeighborsClassifier(n_neighbors=task["knn_k"]),
            }
            for method, classifier in classifiers.items():
                predicted = classifier.fit(ref_Z[:, :n_pcs], label[~query]).predict(query_Z[:, :n_pcs])
                values = {"accuracy": accuracy_score(truth, predicted),
                          # macro-F1 over the cell types present in the query
                          "macro_f1": f1_score(truth, predicted, labels=np.unique(truth), average="macro",
                                               zero_division=0)}
                # neither classifier has a random step, so there is one "seed"
                rows += metric_rows("label_transfer", args.dataset, method, "baseline", args.n_top_genes, n_pcs, 0,
                                    values, subset=query_batch)
        print(f"query {query_batch}: {query.sum()} cells, reference {(~query).sum()} cells", flush=True)
    write_metrics(rows, args.metrics)


if __name__ == "__main__":
    main()
