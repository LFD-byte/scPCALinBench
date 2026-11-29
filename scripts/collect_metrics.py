"""Combine the metrics files of all tasks into results/metrics.tsv.

Every task writes rows with the same columns:
task, dataset, method, n_pcs, metric, value.
"""

import argparse
from pathlib import Path

import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("metrics", nargs="+", type=Path)
    args = parser.parse_args()

    table = pd.concat([pd.read_csv(path, sep="\t") for path in args.metrics], ignore_index=True)
    table = table.sort_values(["task", "dataset", "method", "n_pcs", "metric"])
    args.out.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out, sep="\t", index=False)
    print(f"{len(table)} rows in {args.out}")


if __name__ == "__main__":
    main()
