"""Helpers shared by the scPCALinBench scripts.

Kept deliberately small: reading the settings and the datasets, the
preprocessing arithmetic (highly variable genes, scaling, PCA), a few
metrics, and the common format of the metrics tables.
"""

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
import yaml
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors

METRIC_COLUMNS = ["task", "dataset", "method", "kind", "n_top_genes", "n_pcs", "seed", "subset", "metric", "value"]


def load_config(path="config/config.yaml"):
    return yaml.safe_load(Path(path).read_text())


# ---------------------------------------------------------------- reading data

def read_dataset(settings):
    """Read one dataset as AnnData: X = counts (cells x genes, sparse), and the
    cell annotations renamed to `label`, `batch` and `perturbation` when the
    dataset has them (the column names are in config/config.yaml)."""
    path = Path(settings["path"])
    if settings["format"] == "10x_mtx":
        counts = sp.csr_matrix(scipy.io.mmread(path / "matrix.mtx").T, dtype=np.float32)
        barcodes = (path / "barcodes.tsv").read_text().split()
        # genes.tsv: gene id <tab> gene symbol; the id is unique, the symbol is not
        genes = [line.split("\t")[0] for line in (path / "genes.tsv").read_text().splitlines()]
        obs = pd.DataFrame(index=barcodes)
    elif settings["format"] == "h5ad":
        raw = ad.read_h5ad(path)
        layer = settings.get("counts_layer")
        if layer and layer not in raw.layers:
            raise SystemExit(f"{path}: no layer '{layer}'; layers are {list(raw.layers)}")
        counts = sp.csr_matrix(raw.layers[layer] if layer else raw.X, dtype=np.float32)
        obs = pd.DataFrame(index=raw.obs_names.astype(str))
        for name in ("label", "batch", "perturbation"):
            key = settings.get(f"{name}_key")
            if key:
                if key not in raw.obs:
                    raise SystemExit(f"{path}: no cell annotation '{key}'; columns are {list(raw.obs.columns)}")
                obs[name] = raw.obs[key].astype(str).to_numpy()
        genes = raw.var_names.astype(str)
    else:
        raise SystemExit(f"unknown format '{settings['format']}'")
    if counts.shape != (len(obs), len(genes)):
        raise SystemExit(f"{path}: matrix is {counts.shape}, but there are {len(obs)} cells and {len(genes)} genes")
    if counts.nnz and counts.data.min() < 0:
        raise SystemExit(f"{path}: negative values, so this is not a count matrix; check `counts_layer`")
    return ad.AnnData(X=counts, obs=obs, var=pd.DataFrame(index=pd.Index(genes, name="gene")))


# ------------------------------------------------------------ preprocessing

def top_variable_genes(lognorm, n_top):
    """Indices (sorted) of the genes with the largest variance of the
    log-normalised values. `lognorm` is a sparse cells x genes matrix."""
    mean = np.asarray(lognorm.mean(axis=0)).ravel()
    variance = np.asarray(lognorm.multiply(lognorm).mean(axis=0)).ravel() - mean**2
    n_top = min(n_top, lognorm.shape[1])
    return np.sort(np.argsort(variance, kind="stable")[::-1][:n_top])


def scale(X, mean=None, std=None, max_value=10.0):
    """Centre and scale each gene, then clip. Pass `mean` and `std` to reuse
    the statistics of other cells (for example of a reference)."""
    X = np.array(X, dtype=np.float64)  # a copy, then changed in place to keep memory down
    if mean is None:
        mean, std = X.mean(axis=0), X.std(axis=0, ddof=1)
        std = np.where(std > 0, std, 1.0)
    X -= mean
    X /= std
    np.minimum(X, max_value, out=X)
    return X, mean, std


# ------------------------------------------------------------ perturbations

def targets(label, control, separator):
    """The genes a perturbation label names: () for control cells,
    ('KLF1',) for a single and ('KLF1', 'MAP2K6') for a double perturbation."""
    return () if label == control else tuple(label.split(separator))


def edistance(A, B):
    """E-distance between two groups of cells with squared Euclidean distance,
    as defined by scPerturb (Peidli et al. 2024): 2 x mean distance between the
    groups minus the mean distances within each group (within a group divided
    by N(N-1), the unbiased form). Written in closed form, so no matrix of all
    pairwise distances is needed."""
    def within(X):
        n = len(X)
        return (2 * n * (X**2).sum() - 2 * X.sum(axis=0) @ X.sum(axis=0)) / (n * (n - 1))
    between = (A**2).sum(axis=1).mean() + (B**2).sum(axis=1).mean() - 2 * A.mean(axis=0) @ B.mean(axis=0)
    return float(2 * between - within(A) - within(B))


def fit_pca(X, n_components):
    """Exact PCA. The covariance solver has no random start, so the result
    does not depend on a seed."""
    n_components = min(n_components, min(X.shape) - 1)
    solver = "covariance_eigh" if X.shape[0] >= X.shape[1] else "full"
    return PCA(n_components=n_components, svd_solver=solver).fit(X)


def hvg_scaled(lognorm_adata, genes):
    """Dense scaled matrix of the given genes, in the order of `genes`."""
    return scale(lognorm_adata[:, genes].X.toarray())[0]


# ------------------------------------------------------------------ metrics

def neighbours(embedding, k):
    """Indices of the k nearest neighbours of every cell (itself excluded)."""
    index = NearestNeighbors(n_neighbors=k + 1).fit(embedding)
    return index.kneighbors(embedding, return_distance=False)[:, 1:]


def batch_entropy(knn, batch):
    """Mean entropy of the batches among each cell's neighbours, divided by
    the largest possible value. 0 = every neighbourhood is one batch,
    1 = all batches equally frequent in every neighbourhood."""
    codes, _ = pd.factorize(batch)
    n_batches = codes.max() + 1
    counts = np.stack([(codes[knn] == b).sum(axis=1) for b in range(n_batches)], axis=1)
    p = counts / counts.sum(axis=1, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        entropy = -np.where(p > 0, p * np.log(p), 0.0).sum(axis=1)
    return float(entropy.mean() / np.log(n_batches))


def label_purity(knn, label):
    """Mean share of each cell's neighbours that have the cell's own label."""
    codes, _ = pd.factorize(label)
    return float((codes[knn] == codes[:, None]).mean())


# ------------------------------------------------------------- metrics table

def metric_rows(task, dataset, method, kind, n_top_genes, n_pcs, seed, values, subset="all"):
    """One row per metric in `values` (a dict), in the common format."""
    return [dict(task=task, dataset=dataset, method=method, kind=kind, n_top_genes=n_top_genes, n_pcs=n_pcs,
                 seed=seed, subset=subset, metric=name, value=round(float(value), 6))
            for name, value in values.items()]


def write_metrics(rows, path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=METRIC_COLUMNS).to_csv(path, sep="\t", index=False)
    print(f"{len(rows)} rows in {path}")
