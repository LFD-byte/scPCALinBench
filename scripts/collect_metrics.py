"""Combine the metrics files of all tasks into results/metrics.tsv.

Every task writes rows with the same columns (scripts/sclinbench.py):
task, dataset, method, kind, n_top_genes, n_pcs, seed, subset, metric, value.
"""

import argparse
from pathlib import Path

import pandas as pd

from sclinbench import METRIC_COLUMNS


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("metrics", nargs="+", type=Path)
    args = parser.parse_args()

    table = pd.concat([pd.read_csv(path, sep="\t") for path in args.metrics], ignore_index=True)
    table = table[METRIC_COLUMNS].sort_values(METRIC_COLUMNS[:-1], kind="stable")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out, sep="\t", index=False)
    print(f"{len(table)} rows in {args.out}")


if __name__ == "__main__":
    main()
