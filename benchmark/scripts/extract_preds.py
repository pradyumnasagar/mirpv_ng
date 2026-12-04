#!/usr/bin/env python3
"""Convert each tool's native output to a common predictions TSV: chrom start0 end0 strand score"""
import csv, glob, re, sys, os

def w(rows, out):
    with open(out, "w", newline="") as f:
        x = csv.writer(f, delimiter="\t", lineterminator="\n"); x.writerow(["chrom", "start0", "end0", "strand", "score", "label"]); x.writerows(rows)

def mirpv(run, out, all_peaks=False):
    """strict finalists (default) or all scored peaks (for score sweeps)"""
    path = f"{run}/11/strict_finalists.tsv" if not all_peaks else f"{run}/11/candidates.tsv"
    rows = []
    for r in csv.DictReader(open(path), delimiter="\t"):
        try: s, e = int(r["best_hp_start0"]), int(r["best_hp_end0"])
        except (ValueError, KeyError):
            c = int(r["peak_center0"]); s, e = c - 30, c + 31
        lab = r.get("final_label", "")
        try: sc = float(r["best_rf_score"])
        except ValueError: sc = 0.0
        if lab == "Known-Confirmed": sc = max(sc, 1.0)
        rows.append([r["chrom"], s, e, r["strand"], sc, lab])
    w(rows, out)

def mirdeep2(run, out):
    f = sorted(glob.glob(f"{run}/result_*.csv"))[-1]
    rows = []; hdr = None; sect = None
    for ln in open(f):
        ln = ln.rstrip("\n")
        if ln.startswith("novel miRNAs predicted"): sect = "novel"; hdr = None; continue
        if ln.startswith("mature miRBase miRNAs detected"): sect = "known"; hdr = None; continue
        if ln.startswith("#miRBase miRNAs not detected"): sect = None; continue
        if sect is None or not ln.strip(): continue
        p = ln.split("\t")
        if hdr is None: hdr = p; continue
        d = dict(zip(hdr, p)); m = re.match(r"(.+):(\d+)\.\.(\d+):([+-])", d["precursor coordinate"])
        if not m: continue
        rows.append([m.group(1), int(m.group(2)), int(m.group(3)), m.group(4), float(d["miRDeep2 score"]), sect])
    w(rows, out)

def shortstack(run, out):
    f = f"{run}/Results.txt"
    rows = []
    for r in csv.DictReader(open(f), delimiter="\t"):
        if r.get("MIRNA") != "Y": continue
        rows.append([r["Chrom"], int(r["Start"]) - 1, int(r["End"]), r["Strand"], 1.0, "MIRNA_Y"])
    w(rows, out)

def mipie(run, out, col=2):
    """miPIE: <miRDeep2 run>/OURMETHOD.results (id, p_class0, p_class1) + tmp/precursors.coords.
    All scored candidates are written with their score; threshold at evaluation time (default 0.5)."""
    import glob as _g
    rd = sorted(_g.glob(f"{run}/mirdeep_runs/run_*"))[-1]
    coords = {}
    for ln in open(f"{rd}/tmp/precursors.coords"):
        f = ln.split()
        if len(f) >= 4: coords[f[0].lstrip(">")] = (f[1], int(f[2]), int(f[3]))
    rows = []
    for ln in open(f"{rd}/OURMETHOD.results"):
        pid, p0, p1 = ln.split()[:3]
        if pid not in coords: continue
        st, s, e = coords[pid]
        rows.append([pid.rsplit("_", 1)[0], s, e, st, float(p1 if col == 2 else p0), "miPIE"])
    w(rows, out)

def mirdeepstar(run, out):
    """miRDeep*: <run>/*.result (miR_ID, score, chr, strand, hairPin_loci start-end, ...); all candidates with score."""
    import glob as _g
    rows = []
    for f in _g.glob(f"{run}/*.result"):
        for r in csv.DictReader(open(f), delimiter="\t"):
            try:
                s, e = r["hairPin_loci"].split("-"); sc = float(r["score"])
            except (KeyError, ValueError):
                continue
            rows.append([r["chr"], int(s) - 1, int(e), r["strand"], sc, r["miR_ID"]])
    w(rows, out)

if __name__ == "__main__":
    tool, run, out = sys.argv[1:4]
    {"mirpv": mirpv, "mirpv_all": lambda a, b: mirpv(a, b, True), "mirdeep2": mirdeep2, "shortstack": shortstack, "mipie": mipie, "mirdeepstar": mirdeepstar, "mipie_p0": lambda a, b: mipie(a, b, 1)}[tool](run, out)
