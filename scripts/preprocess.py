"""Preprocess a 10x Genomics count matrix for PCA.

Steps (the usual single-cell recipe, written out with NumPy and SciPy):
filter cells and genes, normalise each cell to the same total count, log1p,
keep the most variable genes, scale each gene to mean 0 and variance 1.

Reads   <matrix-dir>/matrix.mtx, genes.tsv, barcodes.tsv   (genes x cells)
Writes  an .npz file with X (cells x genes, float32), barcodes and genes.

Run from the project folder; the workflow passes the settings from
config/config.yaml.
"""

import argparse
from pathlib import Path

import numpy as np
import scipy.io
import scipy.sparse as sp


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--matrix-dir", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--min-genes", type=int, required=True, help="drop cells with fewer detected genes")
    parser.add_argument("--min-cells", type=int, required=True, help="drop genes detected in fewer cells")
    parser.add_argument("--target-sum", type=float, required=True, help="counts per cell after normalisation")
    parser.add_argument("--n-top-genes", type=int, required=True, help="number of highly variable genes to keep")
    parser.add_argument("--max-value", type=float, required=True, help="clip scaled values at this value")
    args = parser.parse_args()

    counts = sp.csr_matrix(scipy.io.mmread(args.matrix_dir / "matrix.mtx").T, dtype=np.float64)  # cells x genes
    barcodes = np.array((args.matrix_dir / "barcodes.tsv").read_text().split())
    # genes.tsv: gene id <tab> gene symbol; the id is unique, the symbol is not
    genes = np.array([line.split("\t")[0] for line in (args.matrix_dir / "genes.tsv").read_text().splitlines()])
    if counts.shape != (len(barcodes), len(genes)):
        raise SystemExit(f"matrix is {counts.shape}, but there are {len(barcodes)} barcodes and {len(genes)} genes")
    print(f"read {counts.shape[0]} cells x {counts.shape[1]} genes")

    keep_cells = counts.getnnz(axis=1) >= args.min_genes
    counts, barcodes = counts[keep_cells], barcodes[keep_cells]
    keep_genes = counts.getnnz(axis=0) >= args.min_cells
    counts, genes = counts[:, keep_genes], genes[keep_genes]
    print(f"after filtering: {counts.shape[0]} cells x {counts.shape[1]} genes")

    # library-size normalisation, then log(1 + x)
    totals = np.asarray(counts.sum(axis=1)).ravel()
    lognorm = (sp.diags(args.target_sum / totals) @ counts).tocsr().log1p()

    # highly variable genes: largest variance of the log-normalised values
    mean = np.asarray(lognorm.mean(axis=0)).ravel()
    variance = np.asarray(lognorm.multiply(lognorm).mean(axis=0)).ravel() - mean**2
    n_top = min(args.n_top_genes, lognorm.shape[1])
    top = np.sort(np.argsort(variance, kind="stable")[::-1][:n_top])
    X = lognorm[:, top].toarray()
    genes = genes[top]

    # scale each gene, clip extreme values
    X -= X.mean(axis=0)
    std = X.std(axis=0, ddof=1)
    X /= np.where(std > 0, std, 1.0)
    np.clip(X, None, args.max_value, out=X)
    print(f"kept {X.shape[1]} highly variable genes")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.out, X=X.astype(np.float32), barcodes=barcodes, genes=genes)


if __name__ == "__main__":
    main()
