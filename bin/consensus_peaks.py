#!/usr/bin/env python3
"""Build one peak set for all samples.

Within a condition, overlapping peaks of its replicates are merged, and a merged region is
kept if at least --min-replicates different replicates have a peak in it (all replicates,
if the condition has fewer). The kept regions of all conditions are then merged.

Input: a tab-separated file with sample, condition and peak file (BED-like) per line.
Output: PREFIX.bed, PREFIX.saf (for featureCounts) and PREFIX.support.tsv, which lists the
number of supporting replicates per condition.
"""
import argparse
import csv
import sys
from collections import defaultdict


def read_peaks(path):
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            chrom, start, end = line.split("\t")[:3]
            yield chrom, int(start), int(end)


def merge(intervals):
    """Merge overlapping (chrom, start, end, label) tuples; labels are collected in a set."""
    merged = []
    for chrom, start, end, label in sorted(intervals):
        if merged and merged[-1][0] == chrom and start < merged[-1][2]:
            merged[-1][2] = max(merged[-1][2], end)
            merged[-1][3].add(label)
        else:
            merged.append([chrom, start, end, {label}])
    return merged


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("peak_files")
    parser.add_argument("--min-replicates", type=int, default=2)
    parser.add_argument("--prefix", required=True)
    args = parser.parse_args()
    if args.min_replicates < 1:
        sys.exit("--min-replicates must be at least 1")

    by_condition = defaultdict(list)
    replicates = defaultdict(set)
    with open(args.peak_files, newline="") as fh:
        for sample, condition, path in csv.reader(fh, delimiter="\t"):
            if sample in replicates[condition]:
                sys.exit(f"sample {sample} listed twice")
            replicates[condition].add(sample)
            by_condition[condition].extend((*peak, sample) for peak in read_peaks(path))

    supported = []
    for condition, peaks in by_condition.items():
        needed = min(args.min_replicates, len(replicates[condition]))
        for chrom, start, end, samples in merge(peaks):
            if len(samples) >= needed:
                supported.append((chrom, start, end, (condition, len(samples))))

    consensus = merge(supported)
    if not consensus:
        sys.exit("no peak is supported by enough replicates")

    conditions = sorted(replicates)
    with open(f"{args.prefix}.bed", "w") as bed, open(f"{args.prefix}.saf", "w") as saf, open(
        f"{args.prefix}.support.tsv", "w"
    ) as support:
        print("GeneID", "Chr", "Start", "End", "Strand", sep="\t", file=saf)
        print("peak_id", "chrom", "start", "end", *conditions, sep="\t", file=support)
        for chrom, start, end, labels in consensus:
            peak = f"{chrom}:{start + 1}-{end}"  # 1-based, as in genome browsers
            best = defaultdict(int)
            for condition, n in labels:
                best[condition] = max(best[condition], n)
            print(chrom, start, end, peak, sep="\t", file=bed)
            print(peak, chrom, start + 1, end, "+", sep="\t", file=saf)
            print(peak, chrom, start, end, *(best[c] for c in conditions), sep="\t", file=support)


if __name__ == "__main__":
    main()
