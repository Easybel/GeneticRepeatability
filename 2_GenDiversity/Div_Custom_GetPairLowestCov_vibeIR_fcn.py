#!/usr/bin/env python3
"""
pair_min_coverage.py

For each pair of samples defined in a pairs file, read the two pileup files
(columns 1, 2, 4 = chr, pos, coverage), join them on chr + pos, and write
for each sample a file with:   chr  pos  cov_lowest

cov_lowest = min(coverage in sample, coverage in partner) at that position.

Coverage is counted the way PoPoolation's Pileup.pm counts "eucov": the bases
are parsed (read start/end markers and indel sequences removed, '.'/',' turned
into the reference base), bases with quality < --min-qual are dropped, and
the remaining A+T+C+G are counted (upper and lower case). Deletions ('*') and
N are NOT counted, same as PoPoolation. Use --coverage raw to take column 4
as it is instead.

Memory use stays low even for genome-wide pileups: the script never loads a
whole pileup. It first records where each chromosome block starts in the
partner file, then walks both files chromosome by chromosome in a
merge-join. Requirements (true for normal samtools mpileup output):
  * lines of one chromosome are contiguous in the file
  * positions are sorted ascending within a chromosome
The chromosome ORDER may differ between the two files.

Pairs file: one pair per line, two sample names separated by whitespace
(tab or spaces). Empty lines and lines starting with '#' are ignored.
    sampleA   sampleB
    sampleC   sampleD

Pileup files are found as  <pileup-dir>/<sample><suffix>
(default suffix ".pileup"; ".gz" files are read transparently).

Output: <outdir>/<sample>_vs_<partner>.mincov.tsv for both members of each
pair (the two files of a pair have identical content; both are written so
each sample has its own file to pass to the subsampling step).

Example:
    python pair_min_coverage.py --pairs pairs.txt --pileup-dir pileups/ \
        --outdir mincov/ --suffix .pileup
"""

import argparse
import gzip
import os
import re
import sys

QUAL_OFFSET = {"sanger": 33, "illumina": 64}
_STRIP = re.compile(rb"\^.|\$")          # read start (+ mapping quality char) and read end
_INDEL = re.compile(rb"[+-](\d+)")


def make_cov_function(mode, min_qual, encoding):
    """Return f(fields) -> coverage, where fields = split pileup line (bytes)."""
    if mode == "raw":
        return lambda f, path: int(f[3])

    thr = min_qual + QUAL_OFFSET[encoding]

    def eucov(f, path):
        if int(f[3]) == 0:
            return 0
        ref = f[2].upper()
        nucs = f[4]
        qual = f[5].rstrip(b"\r\n")
        # remove indel sequences: +2AG / -1T  (skip the number of chars given)
        if b"+" in nucs or b"-" in nucs:
            out = bytearray()
            i = 0
            # strip ^X first so a mapping-quality char '+'/'-' isn't read as an indel
            nucs = _STRIP.sub(b"", nucs)
            while i < len(nucs):
                m = _INDEL.match(nucs, i)
                if m:
                    i = m.end() + int(m.group(1))
                else:
                    out.append(nucs[i])
                    i += 1
            nucs = bytes(out)
        else:
            nucs = _STRIP.sub(b"", nucs)
        if len(nucs) != len(qual):
            sys.exit(f"ERROR: in {path} at {f[0].decode()}:{f[1].decode()} the number of "
                     f"bases ({len(nucs)}) does not equal the number of qualities ({len(qual)})")
        if min_qual > 0:
            nucs = bytes(n for n, q in zip(nucs, qual) if q >= thr)
        n_ref = nucs.count(b".") + nucs.count(b",") if ref in (b"A", b"C", b"G", b"T") else 0
        return (n_ref
                + nucs.count(b"A") + nucs.count(b"a") + nucs.count(b"C") + nucs.count(b"c")
                + nucs.count(b"G") + nucs.count(b"g") + nucs.count(b"T") + nucs.count(b"t"))

    return eucov


def open_binary(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rb")
    return open(path, "rb")


def parse_line(line, path, cov_fn):
    """Return (chr, pos, cov) from a pileup line given as bytes."""
    f = line.rstrip(b"\r\n").split(b"\t")
    if len(f) < 6:
        sys.exit(f"ERROR: malformed pileup line in {path} (need 6 columns): {line[:100]!r}")
    if len(f) > 6:
        sys.exit(f"ERROR: {path} has more than 6 columns; this script expects "
                 f"single-sample pileups.")
    return f[0].decode(), int(f[1]), cov_fn(f, path)


def index_chromosomes(path):
    """One pass over a pileup: {chr: byte offset of the chromosome's first line}.
    Exits with an error if a chromosome's lines are not contiguous."""
    offsets = {}
    last_chr = None
    with open_binary(path) as fh:
        while True:
            offset = fh.tell()
            line = fh.readline()
            if not line:
                break
            if not line.strip():
                continue
            chrom = line.split(b"\t", 1)[0].decode()
            if chrom != last_chr:
                if chrom in offsets:
                    sys.exit(f"ERROR: chromosome {chrom} is not contiguous in {path}; "
                             f"sort the pileup by chr and pos first.")
                offsets[chrom] = offset
                last_chr = chrom
    return offsets


def iter_chrom(fh, chrom, path, cov_fn):
    """Yield (pos, cov) for one chromosome block, starting at the current offset."""
    last_pos = -1
    while True:
        line = fh.readline()
        if not line:
            return
        if not line.strip():
            continue
        c, pos, cov = parse_line(line, path, cov_fn)
        if c != chrom:
            return
        if pos <= last_pos:
            sys.exit(f"ERROR: positions not sorted ascending in {path} "
                     f"({chrom}:{pos} follows {chrom}:{last_pos}).")
        last_pos = pos
        yield pos, cov


def merge_pair(path_a, path_b, out_paths, keep_unshared, cov_fn, min_cov, max_cov):
    """Merge-join two pileups and write chr, pos, min(cov) to every file in out_paths.
    Returns a dict of counts for the log."""
    idx_b = index_chromosomes(path_b)
    stats = {"shared": 0, "only_a": 0, "only_b": 0, "written": 0, "below_min": 0, "above_max": 0}
    outs = [open(p, "w") for p in out_paths]
    seen_chroms = set()

    def write(chrom, pos, cov):
        stats["written"] += 1
        row = f"{chrom}\t{pos}\t{cov}\n"
        for o in outs:
            o.write(row)

    try:
        with open_binary(path_a) as fa, open_binary(path_b) as fb:
            idx_a = index_chromosomes(path_a)
            for chrom, off_a in idx_a.items():
                seen_chroms.add(chrom)
                fa.seek(off_a)
                gen_a = iter_chrom(fa, chrom, path_a, cov_fn)

                if chrom not in idx_b:
                    for pos, cov in gen_a:
                        stats["only_a"] += 1
                        if keep_unshared:
                            write(chrom, pos, 0)
                    continue

                fb.seek(idx_b[chrom])
                gen_b = iter_chrom(fb, chrom, path_b, cov_fn)
                a = next(gen_a, None)
                b = next(gen_b, None)
                while a is not None or b is not None:
                    if b is None or (a is not None and a[0] < b[0]):
                        stats["only_a"] += 1
                        if keep_unshared:
                            write(chrom, a[0], 0)
                        a = next(gen_a, None)
                    elif a is None or b[0] < a[0]:
                        stats["only_b"] += 1
                        if keep_unshared:
                            write(chrom, b[0], 0)
                        b = next(gen_b, None)
                    else:
                        stats["shared"] += 1
                        low = min(a[1], b[1])
                        if max_cov and max(a[1], b[1]) > max_cov:
                            stats["above_max"] += 1
                        elif low < min_cov:
                            stats["below_min"] += 1
                        else:
                            write(chrom, a[0], low)
                        a = next(gen_a, None)
                        b = next(gen_b, None)

            # chromosomes present only in sample B
            for chrom, off_b in idx_b.items():
                if chrom in seen_chroms:
                    continue
                fb.seek(off_b)
                for pos, cov in iter_chrom(fb, chrom, path_b, cov_fn):
                    stats["only_b"] += 1
                    if keep_unshared:
                        write(chrom, pos, 0)
    finally:
        for o in outs:
            o.close()
    return stats


def read_pairs(path):
    pairs = []
    with open(path) as fh:
        for n, line in enumerate(fh, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            f = line.split()
            if len(f) != 2:
                sys.exit(f"ERROR: line {n} of {path} should have exactly 2 sample names: {line!r}")
            pairs.append((f[0], f[1]))
    if not pairs:
        sys.exit(f"ERROR: no pairs found in {path}")
    return pairs


def find_pileup(pileup_dir, sample, suffix):
    for cand in (sample + suffix, sample + suffix + ".gz"):
        p = os.path.join(pileup_dir, cand)
        if os.path.isfile(p):
            return p
    sys.exit(f"ERROR: no pileup found for sample '{sample}' "
             f"(looked for {sample}{suffix}[.gz] in {pileup_dir})")


def main():
    ap = argparse.ArgumentParser(
        description="Per position, keep the lowest coverage of two paired pileup samples.")
    ap.add_argument("--pairs", required=True,
                    help="file with two sample names per line (whitespace separated)")
    ap.add_argument("--pileup-dir", required=True, help="folder with the pileup files")
    ap.add_argument("--outdir", required=True, help="folder for the output files")
    ap.add_argument("--suffix", default=".pileup",
                    help="pileup file name = <sample><suffix> (default: .pileup)")
    ap.add_argument("--keep-unshared", action="store_true",
                    help="also write positions covered in only one sample, with cov_lowest 0 "
                         "(default: such positions are left out)")
    ap.add_argument("--coverage", choices=["eucov", "raw"], default="eucov",
                    help="eucov (default): quality-filtered A+T+C+G count, as PoPoolation's "
                         "Pileup.pm; raw: column 4 of the pileup as it is")
    ap.add_argument("--min-qual", type=int, default=0,
                    help="minimum base quality for --coverage eucov (default 0; use the "
                         "same value as in the subsampling step)")
    ap.add_argument("--fastq-type", choices=["sanger", "illumina"], default="sanger",
                    help="quality encoding: sanger = offset 33 (all modern data), "
                         "illumina = offset 64 (default: sanger; note PoPoolation's default "
                         "is illumina)")
    ap.add_argument("--min-coverage", type=int, default=0,
                    help="leave out shared positions whose cov_lowest is below this (default 0)")
    ap.add_argument("--max-coverage", type=int, default=0,
                    help="leave out shared positions where EITHER sample exceeds this, as "
                         "PoPoolation drops such positions (default 0 = no limit)")
    args = ap.parse_args()
    cov_fn = make_cov_function(args.coverage, args.min_qual, args.fastq_type)

    pairs = read_pairs(args.pairs)
    os.makedirs(args.outdir, exist_ok=True)

    # find all files first, so a typo fails before hours of work
    files = {s: find_pileup(args.pileup_dir, s, args.suffix) for pair in pairs for s in pair}

    for a, b in pairs:
        out_a = os.path.join(args.outdir, f"{a}_vs_{b}.mincov.tsv")
        out_b = os.path.join(args.outdir, f"{b}_vs_{a}.mincov.tsv")
        print(f"[{a} <-> {b}] merging {files[a]} and {files[b]}", file=sys.stderr)
        st = merge_pair(files[a], files[b], [out_a, out_b], args.keep_unshared, cov_fn,
                        args.min_coverage, args.max_coverage)
        print(f"[{a} <-> {b}] shared positions: {st['shared']}, only in {a}: {st['only_a']}, "
              f"only in {b}: {st['only_b']}"
              + ("" if args.keep_unshared else " (unshared positions not written)")
              + f"; shared but below --min-coverage: {st['below_min']}, above "
              f"--max-coverage: {st['above_max']}; lines written: {st['written']}",
              file=sys.stderr)
        print(f"[{a} <-> {b}] wrote {out_a} and {out_b}", file=sys.stderr)


if __name__ == "__main__":
    main()
