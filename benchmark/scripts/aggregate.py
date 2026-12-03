#!/usr/bin/env python3
"""Evaluate every run, write results/metrics_per_run.tsv, results/metrics_summary.tsv, results/runtime.tsv, results/sweeps.tsv"""
import csv, glob, json, os, re, sys, statistics as st
sys.path.insert(0, os.path.dirname(__file__))
import extract_preds as X, evaluate as E
B = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(B); os.makedirs("results", exist_ok=True)
MB = E.load_mirbase(os.path.join(os.path.dirname(B), "refs/known/hsa_mirbase.gff3"))
TOOLS = {  # run prefix -> (label, mode, extractor, default threshold)
 "mirpv_known": ("miRPV-NG v1.1", "known", "mirpv", None),
 "mirpv_blind": ("miRPV-NG v1.1 (held-out RF)", "blind", "mirpv", None),
 "mirdeep2_known": ("miRDeep2", "known", "mirdeep2", 0.0),
 "mirdeep2_blind": ("miRDeep2", "blind", "mirdeep2", 0.0),
 "shortstack_known": ("ShortStack", "known", "shortstack", None),
 "shortstack_blind": ("ShortStack", "blind", "shortstack", None),
}
rows = []; sweeps = []; runtimes = []
for d in sorted(glob.glob("runs/*_rep[0-9]")):
    name = os.path.basename(d); pre, rep = name.rsplit("_rep", 1)
    if pre not in TOOLS or not os.path.exists(f"runs/{name}.done"): continue
    lab, mode, ex, thr = TOOLS[pre]
    truth = E.load_truth(f"data/sim_rep{rep}.truth.tsv")
    pf = f"{d}/preds.tsv"; getattr(X, ex)(d, pf); P = E.read_preds(pf)
    m = E.evaluate(P, truth, MB, threshold=thr)
    rows.append(dict(run=name, tool=lab, mode=mode, rep=rep, **{k: v for k, v in m.items() if k not in ("fp_by_class", "sensitivity_by_reads")},
                     fp_by_class=json.dumps(m["fp_by_class"]), **{f"sens_{k}": v["sens"] for k, v in m["sensitivity_by_reads"].items()}))
    # runtime
    tf = f"{d}/timing.tsv" if os.path.exists(f"{d}/timing.tsv") else f"{d}.timing.tsv"
    T = list(csv.DictReader(open(tf), delimiter="\t"))
    tot = sum(float(t["wall_s"]) for t in T); rss = max(int(t["max_rss_kb"]) for t in T)
    runtimes.append(dict(run=name, tool=lab, mode=mode, rep=rep, wall_s=round(tot, 1), peak_rss_gb=round(rss / 1e6, 2),
                         stages=";".join(f"{t['stage']}={t['wall_s']}" for t in T)))
    # sweeps
    if ex == "mirdeep2":
        for t in [-10, -5, -2, -1, 0, 1, 2, 3, 5, 10]:
            mm = E.evaluate(P, truth, MB, threshold=t); sweeps.append(dict(run=name, tool=lab, mode=mode, rep=rep, threshold=t, sensitivity=mm["sensitivity"], precision=mm["precision"], F1=mm["F1"], pred_loci=mm["pred_loci"]))
    if ex == "mirpv":
        X.mirpv_all = None
        pa = f"{d}/preds_allpeaks.tsv"; X.mirpv(d, pa, all_peaks=True); PA = E.read_preds(pa)
        for t in [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.65, 0.7, 0.8, 0.9, 0.95]:
            mm = E.evaluate(PA, truth, MB, threshold=t); sweeps.append(dict(run=name, tool=lab, mode=mode, rep=rep, threshold=t, sensitivity=mm["sensitivity"], precision=mm["precision"], F1=mm["F1"], pred_loci=mm["pred_loci"]))
def wtsv(path, R):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(R[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(R)
wtsv("results/metrics_per_run.tsv", rows); wtsv("results/runtime.tsv", runtimes); wtsv("results/sweeps.tsv", sweeps)
# summary mean ± sd over replicates
summ = []
for (lab, mode) in sorted({(r["tool"], r["mode"]) for r in rows}, key=lambda x: (x[1], x[0])):
    R = [r for r in rows if r["tool"] == lab and r["mode"] == mode]; RT = [r for r in runtimes if r["tool"] == lab and r["mode"] == mode]
    f = lambda k, L=R: (f"{st.mean(x[k] for x in L):.3f} ± {st.stdev(x[k] for x in L):.3f}" if len(L) > 1 else f"{L[0][k]:.3f}")
    summ.append(dict(mode=mode, tool=lab, n_reps=len(R), sensitivity=f("sensitivity"), precision=f("precision"), F1=f("F1"),
                     pred_loci=f("pred_loci"), FP=f("FP"), sens_1_9=f("sens_1-9"), sens_10_99=f("sens_10-99"),
                     wall_min=f"{st.mean(x['wall_s'] for x in RT)/60:.1f}", peak_rss_gb=f"{max(x['peak_rss_gb'] for x in RT):.1f}"))
wtsv("results/metrics_summary.tsv", summ)
for s in summ: print(s)
