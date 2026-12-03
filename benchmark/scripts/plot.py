"""Benchmark figure: PR sweeps per mode + end-to-end runtime (reads results/*.tsv)."""
import os, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
B = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(B)
S = pd.read_csv("results/sweeps.tsv", sep="\t"); M = pd.read_csv("results/metrics_per_run.tsv", sep="\t"); R = pd.read_csv("results/runtime.tsv", sep="\t")
col = {"miRDeep2": "#1f77b4", "ShortStack": "#2ca02c", "miRPV-NG v1.1": "#d62728", "miRPV-NG v1.1 (held-out RF)": "#d62728"}
fig, ax = plt.subplots(1, 3, figsize=(18, 5.5), gridspec_kw={"width_ratios": [1, 1, 1.1]})
for i, mode in enumerate(["known", "blind"]):
    a = ax[i]
    for tool, g in S[S["mode"] == mode].groupby("tool"):
        m = g.groupby("threshold")[["sensitivity", "precision"]].mean().reset_index()
        a.plot(m.sensitivity, m.precision, "-o", ms=3, color=col.get(tool), alpha=.6, label=f"{tool} (score sweep)")
    for tool, g in M[M["mode"] == mode].groupby("tool"):
        a.plot(g.sensitivity.mean(), g.precision.mean(), "*", ms=18, color=col.get(tool), mec="k", label=f"{tool} (default output)")
    a.set_xlim(0, 1.02); a.set_ylim(0, 1.02); a.grid(alpha=.3)
    a.set_xlabel("Sensitivity (expressed MirGeneDB precursors)"); a.set_ylabel("Precision")
    a.set_title({"known": "A. Known miRNAs supplied", "blind": "B. No annotation (de novo)"}[mode]); a.legend(fontsize=7, loc="lower left")
order = [(t, m) for m in ("known", "blind") for t in ("miRPV-NG v1.1", "miRPV-NG v1.1 (held-out RF)", "miRDeep2", "ShortStack")
         if not R[(R.tool == t) & (R["mode"] == m)].empty]
vals = [R[(R.tool == t) & (R["mode"] == m)].wall_s.mean() / 60 for t, m in order]
ax[2].barh([f"{t} [{m}]" for t, m in order], vals, color=[col[t] for t, m in order])
for y, v in enumerate(vals): ax[2].text(v, y, f" {v:.1f}", va="center", fontsize=8)
ax[2].set_xlabel("Wall time, minutes per library"); ax[2].set_title("C. End-to-end runtime"); ax[2].invert_yaxis()
plt.tight_layout(); plt.savefig("results/benchmark_figure.png", dpi=200); print("results/benchmark_figure.png")
