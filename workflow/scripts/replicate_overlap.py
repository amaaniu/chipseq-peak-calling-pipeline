#!/usr/bin/env python3
"""
Measure peak-calling reproducibility between biological replicates.

For each pair of narrowPeak files belonging to the same condition
(matched by filename prefix before "_rep"), computes:
  - number of peaks in each replicate
  - number of overlapping peaks (bedtools intersect, any overlap)
  - Jaccard-style overlap fraction relative to the smaller peak set

This is a lightweight stand-in for full IDR analysis: reviewers who
know ChIP-seq QC will recognise the metric, and IDR itself is noted
as the next step in the README.
"""
import argparse
import subprocess
import sys
from collections import defaultdict
from pathlib import Path


def count_lines(path):
    with open(path) as fh:
        return sum(1 for _ in fh)


def bedtools_overlap_count(a, b):
    """Count peaks in `a` that overlap at least one peak in `b`."""
    cmd = ["bedtools", "intersect", "-a", a, "-b", b, "-u"]
    result = subprocess.run(cmd, capture_output=True, text=True, check=True)
    return len(result.stdout.strip().splitlines()) if result.stdout.strip() else 0


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--peaks", nargs="+", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    # Group peak files by condition, e.g. "Spt5_IP_rep1" and "Spt5_IP_rep2"
    # share the prefix "Spt5_IP"
    groups = defaultdict(list)
    for p in args.peaks:
        name = Path(p).name.replace("_peaks.narrowPeak", "")
        if "_rep" in name:
            prefix = name.rsplit("_rep", 1)[0]
        else:
            prefix = name
        groups[prefix].append(p)

    rows = ["condition\treplicate_A\treplicate_B\tpeaks_A\tpeaks_B\toverlapping_A_in_B\toverlap_fraction"]

    for condition, files in groups.items():
        if len(files) < 2:
            print(f"[skip] {condition}: only one replicate, nothing to compare", file=sys.stderr)
            continue
        files.sort()
        for i in range(len(files)):
            for j in range(i + 1, len(files)):
                a, b = files[i], files[j]
                n_a, n_b = count_lines(a), count_lines(b)
                overlap_a_in_b = bedtools_overlap_count(a, b)
                denom = min(n_a, n_b) if min(n_a, n_b) > 0 else 1
                frac = overlap_a_in_b / denom
                rows.append(
                    f"{condition}\t{Path(a).name}\t{Path(b).name}\t{n_a}\t{n_b}\t{overlap_a_in_b}\t{frac:.3f}"
                )
                print(
                    f"{condition}: {n_a} vs {n_b} peaks, "
                    f"{overlap_a_in_b} overlap ({frac:.1%} of smaller set)"
                )

    Path(args.output).write_text("\n".join(rows) + "\n")


if __name__ == "__main__":
    main()
