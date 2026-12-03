#!/usr/bin/env python3
"""
Make the paper figures for miRPV-NG v1.1 into figures/.

  fig_model_roc_pr.png      out-of-fold ROC + PR curves: RF (85 features) vs MFE-only and length-only baselines
  fig_model_buckets.png     AUC of positives vs each negative bucket (N1 shuffles, N2 genomic, N3 structured RNA)
  fig_feature_importance.png top-20 RF feature importances of the released v1.1 model
  fig_benchmark.png         simulated-benchmark comparison with miRDeep2/ShortStack (benchmark/results)
  fig_runtime_stages.png    per-stage wall time of the pipeline on one 5M-read library

usage:  python scripts/make_figures.py [--threads 8]
Feature computation (RNAfold over ~4,500 training sequences) is cached in figures/.cache_features.pkl.
"""
import argparse, json, shutil, sys, warnings
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO)); sys.path.insert(0, str(REPO / "training"))
warnings.filterwarnings("ignore")
import joblib
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import auc, precision_recall_curve, roc_auc_score, roc_curve, average_precision_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

import evaluate_cv as E
from mirpv_ng.features import read_fasta

OUT = REPO / "figures"; OUT.mkdir(exist_ok=True)
plt.rcParams.update({"font.size": 10, "savefig.dpi": 300, "savefig.bbox": "tight"})


def features(threads):
    cache = OUT / ".cache_features.pkl"
    if cache.exists():
        return pd.read_pickle(cache)
    pos = read_fasta(str(REPO / "data/train/hsa_mirgene_premirna.fa"))
    neg = read_fasta(str(REPO / "data/train/negatives_v1.1.fa"))
    df = pd.concat([E.featurize(pos, threads).assign(label=1), E.featurize(neg, threads).assign(label=0)], ignore_index=True)
    df.to_pickle(cache)
    return df


def oof(model_fn, X, y):
    p = np.zeros(len(y))
    for tr, te in StratifiedKFold(5, shuffle=True, random_state=1).split(X, y):
        p[te] = model_fn().fit(X[tr], y[tr]).predict_proba(X[te])[:, 1]
    return p


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--threads", type=int, default=8); a = ap.parse_args()
    df = features(a.threads); df["cls"] = df["id"].map(E.bucket)
    feat = [c for c in df.columns if c not in {"id", "seq", "struct", "mfe", "label", "cls", "grp", "sample_weight"}]
    y = df.label.values
    rf = lambda: RandomForestClassifier(n_estimators=500, class_weight="balanced_subsample", random_state=42, n_jobs=a.threads)
    lr = lambda: make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000, class_weight="balanced"))
    preds = {"RF, 85 features": oof(rf, df[feat].fillna(0).values, y),
             "MFE only (logistic)": oof(lr, df[["mfe_per_nt", "adj_mfe"]].values, y),
             "Length only (RF)": oof(rf, df[["len"]].values, y)}
    colors = {"RF, 85 features": "#d62728", "MFE only (logistic)": "#1f77b4", "Length only (RF)": "#7f7f7f"}

    fig, ax = plt.subplots(1, 2, figsize=(10, 4.5))
    for k, p in preds.items():
        f, t, _ = roc_curve(y, p); ax[0].plot(f, t, color=colors[k], label=f"{k} (AUC {auc(f, t):.3f})")
        pr, rc, _ = precision_recall_curve(y, p); ax[1].plot(rc, pr, color=colors[k], label=f"{k} (AP {average_precision_score(y, p):.3f})")
    ax[0].plot([0, 1], [0, 1], "k:", lw=.8); ax[0].set(xlabel="False positive rate", ylabel="True positive rate", title="A. ROC (5-fold out-of-fold)")
    ax[1].axhline(y.mean(), color="k", ls=":", lw=.8); ax[1].set(xlabel="Recall", ylabel="Precision", title="B. Precision–recall")
    for x in ax: x.legend(fontsize=8, loc="lower right" if x is ax[0] else "lower left"); x.grid(alpha=.3)
    fig.savefig(OUT / "fig_model_roc_pr.png"); plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.5, 4))
    buckets = [("N1", "N1 dinucleotide shuffles"), ("N2", "N2 genomic hairpins"), ("N3", "N3 tRNA/sno/sn/rRNA")]
    w = 0.25
    for i, (k, p) in enumerate(preds.items()):
        vals = []
        for b, _ in buckets:
            m = (df.cls == "POS") | (df.cls == b); vals.append(roc_auc_score(y[m], p[m]))
        ax.bar(np.arange(3) + (i - 1) * w, vals, w, color=colors[k], label=k)
    ax.set_xticks(range(3)); ax.set_xticklabels([n for _, n in buckets]); ax.set_ylim(0.4, 1.01); ax.axhline(.5, color="k", ls=":", lw=.8)
    ax.set_ylabel("ROC-AUC, positives vs bucket"); ax.set_title("Per-bucket separation (v1.1 negatives)"); ax.legend(fontsize=8)
    fig.savefig(OUT / "fig_model_buckets.png"); plt.close(fig)

    imp = pd.read_csv(REPO / "models/hsa_premirna_rf_v1.1_sigmoid.importances.csv", header=0, names=["feature", "importance"])
    fcol, icol = "feature", "importance"
    top = imp.sort_values(icol, ascending=False).head(20)[::-1]
    fig, ax = plt.subplots(figsize=(6, 6)); ax.barh(top[fcol], top[icol], color="#d62728")
    ax.set_xlabel("Mean decrease in impurity"); ax.set_title("Top-20 features, RF v1.1"); fig.savefig(OUT / "fig_feature_importance.png"); plt.close(fig)

    bm = REPO / "benchmark/results"
    if (bm / "benchmark_figure.png").exists():
        shutil.copy(bm / "benchmark_figure.png", OUT / "fig_benchmark.png")
    rt = bm / "runtime.tsv"
    if rt.exists():
        R = pd.read_csv(rt, sep="\t"); r = R[R.run.str.startswith("mirpv_known")].iloc[0]
        st = [s.split("=") for s in r.stages.split(";")]
        names = [s[0] for s in st]; vals = [float(s[1]) / 60 for s in st]
        fig, ax = plt.subplots(figsize=(6.5, 4)); ax.barh(names[::-1], vals[::-1], color="#d62728")
        ax.set_xlabel("Wall time (min), 5M reads, 18 threads"); ax.set_title(f"Pipeline stages ({r.wall_s/60:.1f} min total)")
        fig.savefig(OUT / "fig_runtime_stages.png"); plt.close(fig)
    print("figures written to", OUT)
    for p in sorted(OUT.glob("*.png")): print("  ", p.name)


if __name__ == "__main__":
    main()
