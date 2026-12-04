"""
Read-based mature miRNA identification (sRNA-seq mode).

For every strict finalist, the reads placed inside its hairpin (fastq-to-peaks
--placed-reads-out) are split into the two arms at the hairpin midpoint. The arm
with more reads is the dominant (mature) arm; its mature 5' end is the most
common read 5' end on that arm, and its length is the most common length among
reads starting there. The other arm gives the star in the same way.
This is the standard way sRNA-seq tools assign the mature strand (the read with
the highest count defines the dominant isoform).

Output: mature_reads.tsv with genomic mature/star coordinates, read counts and
5' homogeneity, plus a confidence flag:
  "reads"      >= 5 reads on the dominant arm
  "low_reads"  1-4 reads
  "no_reads"   nothing in the hairpin (no call)
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
from pathlib import Path

import numpy as np

FIELDS = ["peak_id", "chrom", "strand", "hairpin_start0", "hairpin_end0", "final_label", "n_reads",
          "mature_arm", "mature_start0", "mature_end0", "mature_reads", "mature_5p_frac",
          "star_start0", "star_end0", "star_reads", "confidence"]


def load_reads(path):
    idx = collections.defaultdict(list)
    with gzip.open(path, "rt") as f:
        next(f)
        for ln in f:
            c, a, b, st = ln.rstrip("\n").split("\t")
            idx[(c, st)].append((int(a), int(b)))
    out = {}
    for k, v in idx.items():
        arr = np.array(sorted(v), dtype=np.int64)
        out[k] = (arr[:, 0], arr[:, 1])
    return out


def reads_in(idx, chrom, strand, s, e, slack=3):
    if (chrom, strand) not in idx:
        return np.zeros(0, int), np.zeros(0, int)
    st, en = idx[(chrom, strand)]
    lo, hi = np.searchsorted(st, s - slack), np.searchsorted(st, e + slack, "right")
    a, b = st[lo:hi], en[lo:hi]
    k = b <= e + slack
    return a[k], b[k]


def call_arm(a, b, strand):
    """modal 5' end and modal length at that end; returns (start0, end0, n_at_5p, frac)."""
    five = a if strand == "+" else b
    vals, cnt = np.unique(five, return_counts=True)
    p5 = vals[np.argmax(cnt)]
    sel = five == p5
    lens = (b - a)[sel]
    lv, lc = np.unique(lens, return_counts=True)
    L = int(lv[np.argmax(lc)])
    s0, e0 = (int(p5), int(p5) + L) if strand == "+" else (int(p5) - L, int(p5))
    return s0, e0, int(sel.sum()), float(sel.mean())


def run(args):
    idx = load_reads(args.placed_reads)
    out = Path(args.out); out.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with open(args.strict_finalists_tsv) as f, out.open("w", newline="") as g:
        w = csv.DictWriter(g, fieldnames=FIELDS, delimiter="\t"); w.writeheader()
        for r in csv.DictReader(f, delimiter="\t"):
            try:
                hs, he = int(r["best_hp_start0"]), int(r["best_hp_end0"])
            except (ValueError, KeyError):
                c = int(r["peak_center0"]); hs, he = c - 35, c + 36
            chrom, strand = r["chrom"], r["strand"]
            a, b = reads_in(idx, chrom, strand, hs, he)
            row = dict(peak_id=r["peak_id"], chrom=chrom, strand=strand, hairpin_start0=hs, hairpin_end0=he,
                       final_label=r.get("final_label", ""), n_reads=len(a))
            if len(a) == 0:
                row["confidence"] = "no_reads"; w.writerow(row); continue
            mid = (hs + he) / 2.0
            left = (a + b) / 2.0 < mid
            groups = {("5p" if strand == "+" else "3p"): left, ("3p" if strand == "+" else "5p"): ~left}
            dom = max(groups, key=lambda k: int(groups[k].sum()))
            oth = "3p" if dom == "5p" else "5p"
            ms, me, mn, mf = call_arm(a[groups[dom]], b[groups[dom]], strand)
            row.update(mature_arm=dom, mature_start0=ms, mature_end0=me, mature_reads=mn,
                       mature_5p_frac=round(mf, 3), confidence="reads" if int(groups[dom].sum()) >= 5 else "low_reads")
            if groups[oth].sum() > 0:
                ss, se, sn, _ = call_arm(a[groups[oth]], b[groups[oth]], strand)
                row.update(star_start0=ss, star_end0=se, star_reads=sn)
            w.writerow(row); n += 1
    print(f"[read-mature] {n} finalists with a read-based mature call -> {out}")
    return 0


def build_argparser():
    ap = argparse.ArgumentParser(description="Read-based mature miRNA identification for strict finalists")
    ap.add_argument("--strict-finalists-tsv", required=True)
    ap.add_argument("--placed-reads", required=True, help="fastq-to-peaks --placed-reads-out .tsv.gz")
    ap.add_argument("--out", required=True)
    return ap


def main(argv=None):
    return run(build_argparser().parse_args(argv))


if __name__ == "__main__":
    raise SystemExit(main())
