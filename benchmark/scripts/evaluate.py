#!/usr/bin/env python3
"""
Score miRNA-locus predictions against the simulation truth.

Predictions (TSV): chrom, start0, end0, strand, score  (one row per predicted precursor)
Rules
 * predictions on the same strand that overlap are merged into one predicted locus (max score)
 * a predicted locus is a TP if it overlaps (>=1 nt, same strand) a MirGeneDB precursor
 * a predicted locus overlapping only a miRBase-only (not MirGeneDB) precursor is 'ambiguous'
   and excluded from precision (no reads were simulated there, so it is rare)
 * every other predicted locus is a FP, labelled by the decoy class it overlaps
 * sensitivity = expressed MirGeneDB precursors hit / expressed precursors with >= min_reads reads
"""
import argparse, csv, json, re, sys
from collections import defaultdict

def load_truth(path):
    T = []
    for r in csv.DictReader(open(path), delimiter="\t"):
        r["start0"] = int(r["start0"]); r["end0"] = int(r["end0"]); r["n_reads"] = int(r["n_reads"]); r["expressed"] = int(r["expressed"])
        T.append(r)
    return T

def load_mirbase(path):
    out = []
    for ln in open(path):
        if ln.startswith("#"): continue
        f = ln.split("\t")
        if len(f) > 8 and f[2] == "miRNA_primary_transcript":
            out.append((f[0], int(f[3]) - 1, int(f[4]), f[6]))
    return out

def index(items, key=lambda x: x):
    d = defaultdict(list)
    for it in items:
        c, s, e, st = key(it); d[(c, st)].append((s, e, it))
    return d

def hits(idx, c, s, e, st):
    return [it for a, b, it in idx.get((c, st), []) if a < e and s < b]

def merge(preds):
    preds = sorted(preds, key=lambda p: (p[0], p[3], p[1]))
    out = []
    for c, s, e, st, sc in preds:
        if out and out[-1][0] == c and out[-1][3] == st and s < out[-1][2]:
            o = out[-1]; out[-1] = (c, o[1], max(o[2], e), st, max(o[4], sc))
        else:
            out.append((c, s, e, st, sc))
    return out

def evaluate(preds, truth, mirbase, min_reads=1, threshold=None):
    if threshold is not None:
        preds = [p for p in preds if p[4] >= threshold]
    loci = merge(preds)
    mir = [t for t in truth if t["class"] == "miRNA"]
    tidx = index(mir, key=lambda t: (t["chrom"], t["start0"], t["end0"], t["strand"]))
    didx = index([t for t in truth if t["class"] != "miRNA"], key=lambda t: (t["chrom"], t["start0"], t["end0"], t["strand"]))
    didx_any = index([t for t in truth if t["class"] != "miRNA"], key=lambda t: (t["chrom"], t["start0"], t["end0"], "."))
    midx = index(mirbase)
    hit_ids = set(); tp = fp = amb = 0; fp_class = defaultdict(int)
    for c, s, e, st, sc in loci:
        h = hits(tidx, c, s, e, st)
        if h:
            tp += 1; hit_ids.update(t["locus_id"] for t in h); continue
        if hits(midx, c, s, e, st):
            amb += 1; continue
        fp += 1
        d = hits(didx, c, s, e, st)
        if d: fp_class[d[0]["class"]] += 1
        else:
            d2 = hits(didx_any, c, s, e, ".")
            fp_class[(d2[0]["class"] + "_antisense") if d2 else "other_genomic"] += 1
    pos = [t for t in mir if t["expressed"] and t["n_reads"] >= min_reads]
    found = [t for t in pos if t["locus_id"] in hit_ids]
    sens = len(found) / len(pos) if pos else 0.0
    prec = tp / (tp + fp) if tp + fp else 0.0
    f1 = 2 * sens * prec / (sens + prec) if sens + prec else 0.0
    bins = {}
    for lo, hi, lab in ((1, 10, "1-9"), (10, 100, "10-99"), (100, 1000, "100-999"), (1000, 10**12, ">=1000")):
        p = [t for t in pos if lo <= t["n_reads"] < hi]
        bins[lab] = dict(n=len(p), sens=round(sum(t["locus_id"] in hit_ids for t in p) / len(p), 4) if p else None)
    return dict(pred_loci=len(loci), TP=tp, FP=fp, ambiguous=amb, positives=len(pos), found=len(found),
                sensitivity=round(sens, 4), precision=round(prec, 4), F1=round(f1, 4),
                fp_by_class=dict(fp_class), sensitivity_by_reads=bins)

def read_preds(path):
    P = []
    for r in csv.DictReader(open(path), delimiter="\t"):
        P.append((r["chrom"], int(r["start0"]), int(r["end0"]), r["strand"], float(r.get("score") or 0)))
    return P

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--preds", required=True); ap.add_argument("--truth", required=True)
    ap.add_argument("--mirbase-gff", required=True); ap.add_argument("--threshold", type=float, default=None)
    a = ap.parse_args()
    print(json.dumps(evaluate(read_preds(a.preds), load_truth(a.truth), load_mirbase(a.mirbase_gff), threshold=a.threshold), indent=1))
