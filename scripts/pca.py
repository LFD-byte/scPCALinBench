"""PCA of the most variable genes: the shared first step of every task.

Reads   data/processed/<dataset>/lognorm.h5ad
Writes  an .h5ad file without X: obs (cell annotations), obsm['X_pca'] (cells x PCs),
        var (the selected genes with their mean and std), varm['PCs'] (genes x PCs),
        and a table with the variance explained by each PC.
"""

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from sclinbench import fit_pca, load_config, scale, top_variable_genes


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--lognorm", required=True, type=Path)
    parser.add_argument("--n-top-genes", required=True, type=int)
    parser.add_argument("--config", default="config/config.yaml")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--variance", required=True, type=Path, help="table of explained variance per PC")
    args = parser.parse_args()

    config = load_config(args.config)
    lognorm = ad.read_h5ad(args.lognorm)
    top = top_variable_genes(lognorm.X, args.n_top_genes)
    X, mean, std = scale(lognorm.X[:, top].toarray(), max_value=config["preprocess"]["max_value"])
    pca = fit_pca(X, config["pca"]["n_components"])

    var = pd.DataFrame({"mean": mean, "std": std}, index=lognorm.var_names[top])
    out = ad.AnnData(obs=lognorm.obs, var=var)
    out.obsm["X_pca"] = pca.transform(X).astype(np.float32)
    out.varm["PCs"] = pca.components_.T.astype(np.float32)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.write_h5ad(args.out)

    ratio = pca.explained_variance_ratio_
    table = pd.DataFrame({"pc": np.arange(1, len(ratio) + 1), "explained_variance_ratio": ratio,
                          "cumulative": np.cumsum(ratio)})
    args.variance.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.variance, sep="\t", index=False, float_format="%.6f")
    print(f"{len(ratio)} PCs explain {ratio.sum():.1%} of the variance of {X.shape[1]} genes in {X.shape[0]} cells")


if __name__ == "__main__":
    main()
