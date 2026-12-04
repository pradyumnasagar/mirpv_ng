"""Score miRDeep* (score > 0, same cutoff as miRDeep2) and miPIE (blind, p>=0.5) simulated replicates."""
import os, sys, json, csv, statistics as st
sys.path.insert(0, os.path.dirname(__file__)); import extract_preds as X, evaluate as E
B = "/home/pradyumna/work/mirpv/speed_and_benchmark/benchmark"; os.chdir(B)
MB = E.load_mirbase("/home/pradyumna/work/mirpv/mirpv_run_ready/refs/known/hsa/hsa_mirbase.gff3")
out = []
for pre, ex, thr in (("mirdeepstar", "mirdeepstar", 0.0), ("mipie_blind", "mipie", 0.5)):
    for rep in (1, 2, 3):
        d = f"runs/{pre}_rep{rep}"
        if not os.path.exists(d + ".done"): continue
        getattr(X, ex)(d, d + "/preds.tsv")
        m = E.evaluate(E.read_preds(d + "/preds.tsv"), E.load_truth(f"data/sim_rep{rep}.truth.tsv"), MB, threshold=thr)
        T = list(csv.DictReader(open(d + "/timing.tsv"), delimiter="\t")) if os.path.exists(d + "/timing.tsv") else []
        out.append(dict(run=pre, rep=rep, sens=m["sensitivity"], prec=m["precision"], f1=m["F1"] if "F1" in m else m["f1_score"],
                        wall_min=round(sum(float(t["wall_s"]) for t in T) / 60, 1) if T else None,
                        rss_gb=round(max(int(t["max_rss_kb"]) for t in T) / 1e6, 2) if T else None))
for r in out: print(r)
for pre in ("mirdeepstar", "mipie_blind"):
    R = [r for r in out if r["run"] == pre]
    if R: print(pre, {k: round(st.mean(r[k] for r in R), 3) for k in ("sens", "prec", "f1")}, "sdF1", round(st.pstdev(r["f1"] for r in R), 3))
json.dump(out, open("results/extra_tools.json", "w"), indent=1)
