"""Label transfer reference: Scanpy's `ingest`.

Reads   data/processed/<dataset>/lognorm.h5ad (needs `label` and `batch`)
Writes  metrics rows in the same format as scripts/label_transfer.py.

Same design as the baseline: each batch in turn is the query, and the
variable genes and the scaling come from the reference only. Scanpy then
computes its own PCA and neighbour graph of the reference and maps the query.
"""

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import scanpy as sc
from sklearn.metrics import accuracy_score, f1_score

from sclinbench import load_config, metric_rows, scale, top_variable_genes, write_metrics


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
        is_query = batch == query_batch
        top = top_variable_genes(adata.X[~is_query], args.n_top_genes)
        ref_X, mean, std = scale(adata.X[~is_query][:, top].toarray(), max_value=config["preprocess"]["max_value"])
        query_X = scale(adata.X[is_query][:, top].toarray(), mean, std, config["preprocess"]["max_value"])[0]
        truth = label[is_query]
        for seed in task["ingest_seeds"]:
            for n_pcs in config["n_pcs"]:
                ref = ad.AnnData(ref_X.astype(np.float32), obs=adata.obs[~is_query].copy())
                ref.obs["label"] = ref.obs["label"].astype("category")
                query = ad.AnnData(query_X.astype(np.float32), obs=adata.obs[is_query][[]].copy())
                # ingest uses every PC stored in the reference, so store exactly n_pcs of them
                sc.pp.pca(ref, n_comps=min(n_pcs, min(ref.shape) - 1), svd_solver="arpack", random_state=seed)
                sc.pp.neighbors(ref, n_neighbors=task["knn_k"], random_state=seed)
                sc.tl.ingest(query, ref, obs="label", embedding_method="pca")
                predicted = query.obs["label"].astype(str).to_numpy()
                values = {"accuracy": accuracy_score(truth, predicted),
                          "macro_f1": f1_score(truth, predicted, labels=np.unique(truth), average="macro",
                                               zero_division=0)}
                rows += metric_rows("label_transfer", args.dataset, "scanpy_ingest", "reference", args.n_top_genes,
                                    n_pcs, seed, values, subset=query_batch)
        print(f"query {query_batch}: done", flush=True)
    write_metrics(rows, args.metrics)


if __name__ == "__main__":
    main()
