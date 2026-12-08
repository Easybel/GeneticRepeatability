#!/usr/bin/env python3
"""
Window-based coverage summary from `samtools depth -a` output.

For each sample (one *_cov.txt file per sample) the genome is split into
non-overlapping windows of size w per chromosome. For every window it reports:
  chr, start, end, mid (middle position), mean_cov,
  n_cov_gt20, n_cov_gt30, n_cov_gt40   (number of positions with coverage > 20/30/40)
and writes one CSV per sample: <outdir>/<sample>_win<w>.csv

Input format (tab-separated, no header):  chr  pos  depth

Usage examples:
  python window_coverage.py -w 1000 -o win_out  /path/to/bams/*_cov.txt
  python window_coverage.py -w 5000 -i /path/to/bams -o win_out
"""

import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd


def summarise_sample(cov_file, w, thresholds, chunksize=5_000_000):
    """Stream the depth file in chunks and aggregate per (chr, window)."""
    partials = []
    reader = pd.read_csv(
        cov_file,
        sep="\t",
        header=None,
        usecols=[0, 1, 2],
        names=["chr", "pos", "depth"],
        dtype={"chr": str, "pos": np.int64, "depth": np.int32},
        chunksize=chunksize,
    )
    for chunk in reader:
        # window index: positions 1..w -> 0, w+1..2w -> 1, ...
        chunk["win"] = (chunk["pos"] - 1) // w
        for t in thresholds:
            chunk[f"n_cov_gt{t}"] = (chunk["depth"] > t).astype(np.int64)
        agg = {
            "depth": ["sum", "count"],
            "pos": ["min", "max"],
            **{f"n_cov_gt{t}": "sum" for t in thresholds},
        }
        g = chunk.groupby(["chr", "win"], sort=False).agg(agg)
        g.columns = ["cov_sum", "n_pos", "pos_min", "pos_max"] + [
            f"n_cov_gt{t}" for t in thresholds
        ]
        partials.append(g)

    if not partials:
        return pd.DataFrame()

    # A window can be split across two chunks -> combine the partial sums
    allp = pd.concat(partials)
    agg2 = {
        "cov_sum": "sum",
        "n_pos": "sum",
        "pos_min": "min",
        "pos_max": "max",
        **{f"n_cov_gt{t}": "sum" for t in thresholds},
    }
    res = allp.groupby(level=["chr", "win"], sort=False).agg(agg2).reset_index()

    res["start"] = res["win"] * w + 1
    # end = full window end, or the last position seen (for the last, shorter window)
    res["end"] = np.minimum(res["start"] + w - 1, res["pos_max"])
    res["mid"] = (res["start"] + res["end"]) // 2
    res["mean_cov"] = res["cov_sum"] / res["n_pos"]

    cols = ["chr", "start", "end", "mid", "n_pos", "mean_cov"] + [
        f"n_cov_gt{t}" for t in thresholds
    ]
    return res[cols]


def sample_name(path, suffix):
    base = os.path.basename(path)
    for s in (suffix, ".txt.gz", ".txt"):
        if base.endswith(s):
            return base[: -len(s)]
    return base


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("files", nargs="*", help="coverage files (samtools depth -a output)")
    ap.add_argument("-i", "--input-dir", help="directory to search for coverage files")
    ap.add_argument("-p", "--pattern", default="*_cov.txt",
                    help="glob pattern used with --input-dir (default: *_cov.txt)")
    ap.add_argument("-w", "--window", type=int, required=True, help="window size in bp")
    ap.add_argument("-t", "--thresholds", type=int, nargs="+", default=[20, 30, 40],
                    help="coverage thresholds (default: 20 30 40)")
    ap.add_argument("-o", "--outdir", default=".", help="output directory")
    ap.add_argument("--chunksize", type=int, default=5_000_000,
                    help="lines read per chunk (lower if memory is tight)")
    args = ap.parse_args()

    files = list(args.files)
    if args.input_dir:
        files += sorted(glob.glob(os.path.join(args.input_dir, args.pattern)))
    if not files:
        sys.exit("No coverage files given/found.")

    os.makedirs(args.outdir, exist_ok=True)
    suffix = args.pattern.lstrip("*") if args.pattern.startswith("*") else "_cov.txt"

    for f in files:
        name = sample_name(f, suffix)
        print(f"[{name}] processing {f} ...", flush=True)
        df = summarise_sample(f, args.window, args.thresholds, args.chunksize)
        out = os.path.join(args.outdir, f"{name}_win{args.window}.csv")
        df.to_csv(out, index=False, float_format="%.3f")
        print(f"[{name}] {len(df)} windows -> {out}", flush=True)


if __name__ == "__main__":
    main()
