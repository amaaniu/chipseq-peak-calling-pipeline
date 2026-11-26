#!/usr/bin/env python3
"""
Build a one-page summary of the pipeline run: peak counts and widths
per sample, plus mapping rate from samtools flagstat, as a TSV table
and a PNG figure. This is the "so what" layer on top of the raw
pipeline output — the kind of thing you'd actually show a PI.
"""
import argparse
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


def parse_narrowpeak(path):
    cols = [
        "chrom", "start", "end", "name", "score", "strand",
        "signalValue", "pValue", "qValue", "summit",
    ]
    df = pd.read_csv(path, sep="\t", header=None, names=cols)
    df["width"] = df["end"] - df["start"]
    return df


def parse_flagstat(path):
    text = Path(path).read_text()
    total_match = re.search(r"^(\d+) \+ \d+ in total", text, re.MULTILINE)
    mapped_match = re.search(r"^(\d+) \+ \d+ mapped \(", text, re.MULTILINE)
    total = int(total_match.group(1)) if total_match else None
    mapped = int(mapped_match.group(1)) if mapped_match else None
    rate = (mapped / total * 100) if total else None
    return total, mapped, rate


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--peaks", nargs="+", required=True)
    parser.add_argument("--flagstats", nargs="+", required=True)
    parser.add_argument("--filtered-flagstats", nargs="+", required=True)
    parser.add_argument("--out-table", required=True)
    parser.add_argument("--out-figure", required=True)
    args = parser.parse_args()

    # --- peak stats per IP sample ---
    peak_rows = []
    for p in args.peaks:
        sample = Path(p).name.replace("_peaks.narrowPeak", "")
        df = parse_narrowpeak(p)
        peak_rows.append({
            "sample": sample,
            "n_peaks": len(df),
            "median_width_bp": int(df["width"].median()) if len(df) else 0,
            "median_qvalue_-log10": round(float(df["qValue"].median()), 2) if len(df) else None,
        })
    peak_df = pd.DataFrame(peak_rows)

    # --- mapping stats per all samples ---
    map_rows = []
    for f in args.flagstats:
        sample = Path(f).name.replace(".flagstat.txt", "")
        total, mapped, rate = parse_flagstat(f)
        map_rows.append({"sample": sample, "total_reads": total, "mapped_reads": mapped,
                          "mapping_rate_pct": round(rate, 2) if rate else None})
    map_df = pd.DataFrame(map_rows)

    # --- reads retained after MAPQ/proper-pair filtering + dedup ---
    filt_rows = []
    for f in args.filtered_flagstats:
        sample = Path(f).name.replace(".filtered.flagstat.txt", "")
        total, mapped, _ = parse_flagstat(f)
        filt_rows.append({"sample": sample, "reads_after_filter_dedup": mapped})
    filt_df = pd.DataFrame(filt_rows)

    summary = map_df.merge(peak_df, on="sample", how="left").merge(filt_df, on="sample", how="left")
    summary["pct_retained_after_filter_dedup"] = (
        summary["reads_after_filter_dedup"] / summary["total_reads"] * 100
    ).round(2)
    summary.to_csv(args.out_table, sep="\t", index=False)
    print(summary.to_string(index=False))

    # --- figure: mapping rate (all samples) + peak count (IP samples) ---
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))

    axes[0].bar(map_df["sample"], map_df["mapping_rate_pct"], color="#1F3A5F")
    axes[0].set_ylabel("Mapping rate (%)")
    axes[0].set_title("Alignment rate per sample")
    axes[0].tick_params(axis="x", rotation=45)
    axes[0].set_ylim(0, 100)

    if len(peak_df):
        axes[1].bar(peak_df["sample"], peak_df["n_peaks"], color="#C0392B")
        axes[1].set_ylabel("Number of peaks (q < 0.05)")
        axes[1].set_title("MACS3 peak calls per IP sample")
        axes[1].tick_params(axis="x", rotation=45)

    fig.tight_layout()
    fig.savefig(args.out_figure, dpi=150)
    print(f"Figure written to {args.out_figure}")


if __name__ == "__main__":
    main()
