#!/usr/bin/env python3
"""Merge per-sample featureCounts tables into one gene (or peak) x sample count matrix.

The sample name is the file name without '.featureCounts.tsv'. All tables must list the
same features; a difference is an error, not a silent fill with zeros.
"""
import argparse
import csv
import sys
from pathlib import Path

SUFFIX = ".featureCounts.tsv"


def read_counts(path):
    counts = {}
    with open(path, newline="") as fh:
        rows = csv.reader((line for line in fh if not line.startswith("#")), delimiter="\t")
        header = next(rows, None)
        if not header or header[0] != "Geneid" or len(header) != 7:
            sys.exit(f"{path}: not a single-sample featureCounts table")
        for row in rows:
            if row[0] in counts:
                sys.exit(f"{path}: gene {row[0]} listed twice")
            counts[row[0]] = row[6]
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("tables", nargs="+", type=Path)
    parser.add_argument("--out", required=True)
    parser.add_argument("--id-name", default="gene_id", help="header of the first column")
    args = parser.parse_args()

    samples = {}
    for path in sorted(args.tables):
        if not path.name.endswith(SUFFIX):
            sys.exit(f"{path}: file name does not end with {SUFFIX}")
        samples[path.name[: -len(SUFFIX)]] = read_counts(path)

    names = list(samples)
    genes = list(samples[names[0]])
    for name in names[1:]:
        if set(samples[name]) != set(genes):
            sys.exit(f"{name} and {names[0]} were counted with different annotations")

    with open(args.out, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow([args.id_name, *names])
        for gene in genes:
            writer.writerow([gene, *(samples[name][gene] for name in names)])


if __name__ == "__main__":
    main()
