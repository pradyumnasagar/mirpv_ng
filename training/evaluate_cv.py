#!/usr/bin/env python3
"""
Cross-validated evaluation of the pre-miRNA RF for a positives/negatives pair (v1.1).

Reports (mean ± sd):
  * 5x5 repeated stratified CV of the RF recipe used by train_premirna_model.py
    (500 trees, class_weight=balanced_subsample, seed 42): ROC-AUC, PR-AUC,
    precision, recall, F1, MCC at threshold 0.5, plus false-positive rate per
    negative bucket and the N3-specific AUC (positives vs N3 only).
  * Family-aware CV (StratifiedGroupKFold): all precursors of a MirGeneDB family,
    and the N1 shuffles derived from them, are kept in the same fold.
  * Baselines (logistic regression, same CV): MFE-only (mfe_per_nt, adj_mfe)
    and length-only (len; logistic and RF, since length bias can be two-sided). A high length-only AUC means length alone separates
    the classes, i.e. a length bias in the negative set.

usage: python training/evaluate_cv.py --pos P.fa --neg N.fa --out results.json [--threads 16]
"""
import argparse, json, re, sys, warnings
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
warnings.filterwarnings("ignore")
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (average_precision_score, f1_score, matthews_corrcoef,
                             precision_score, recall_score, roc_auc_score)
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedGroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from mirpv_ng.features import read_fasta, compute_features_for_sequences


def _feat(chunk):
    return compute_features_for_sequences(chunk, "extended", tier2_enabled=True)


def featurize(records, threads):
    chunks = [records[i:i + 50] for i in range(0, len(records), 50)]
    with Pool(threads) as p:
        return pd.concat(p.map(_feat, chunks), ignore_index=True)


def family(pid):
    return re.split(r"-P\d|-v\d|_", pid.replace("Hsa-", "").replace("_pre", ""))[0]


def group_of(rid):
    if rid.startswith("N1|"):
        m = re.search(r"orig=([^|]+)", rid)
        return "fam:" + family(m.group(1)) if m else rid
    if rid.startswith("shuffle_"):
        m = re.match(r"shuffle_(.+_pre)_\d+", rid)
        return "fam:" + family(m.group(1)) if m else rid
    if rid.startswith("N"):
        return rid
    return "fam:" + family(rid.split()[0])


def bucket(rid):
    for b in ("N1", "N2", "N3"):
        if rid.startswith(b + "|"):
            return b
    if rid.startswith("shuffle_"):
        return "N1"
    if rid.startswith("ENST"):
        return "N2"
    return "POS"


def metrics(y, p, cls, thr=0.5):
    pr = (p >= thr).astype(int)
    d = dict(roc_auc=roc_auc_score(y, p), pr_auc=average_precision_score(y, p),
             precision=precision_score(y, pr, zero_division=0), recall=recall_score(y, pr),
             f1=f1_score(y, pr), mcc=matthews_corrcoef(y, pr))
    for b in ("N1", "N2", "N3"):
        if (cls == b).any():
            d[f"fpr_{b}"] = pr[cls == b].mean()
            m = (cls == "POS") | (cls == b)
            d[f"roc_auc_pos_vs_{b}"] = roc_auc_score(y[m], p[m])
    return d


def cv_eval(X, y, cls, make, splits):
    rows = []
    for tr, te in splits:
        mdl = make().fit(X[tr], y[tr])
        rows.append(metrics(y[te], mdl.predict_proba(X[te])[:, 1], cls[te]))
    r = pd.DataFrame(rows)
    return {k: f"{r[k].mean():.3f} ± {r[k].std():.3f}" for k in r}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pos", required=True); ap.add_argument("--neg", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--feature-cache", default=None)
    a = ap.parse_args()
    if a.feature_cache and Path(a.feature_cache).exists():
        df = pd.read_pickle(a.feature_cache)
    else:
        pos = read_fasta(a.pos); neg = read_fasta(a.neg)
        df = pd.concat([featurize(pos, a.threads).assign(label=1), featurize(neg, a.threads).assign(label=0)],
                       ignore_index=True)
        if a.feature_cache:
            df.to_pickle(a.feature_cache)
    df["cls"] = df["id"].map(bucket); df["grp"] = df["id"].map(group_of)
    feat = [c for c in df.columns if c not in {"id", "seq", "struct", "mfe", "label", "cls", "grp", "sample_weight"}]
    y = df.label.values; cls = df.cls.values
    rf = lambda: RandomForestClassifier(n_estimators=500, class_weight="balanced_subsample", random_state=42, n_jobs=a.threads)
    lr = lambda: make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000, class_weight="balanced"))
    rsk = list(RepeatedStratifiedKFold(n_splits=5, n_repeats=5, random_state=1).split(df, y))
    sgk = list(StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=1).split(df, y, df.grp.values))
    out = {"n_pos": int(y.sum()), "n_neg": int((y == 0).sum()),
           "neg_buckets": df[df.label == 0].cls.value_counts().to_dict(),
           "length_pos_median": float(df[df.label == 1]["len"].median()),
           "length_neg_median_by_bucket": df[df.label == 0].groupby("cls")["len"].median().to_dict(),
           "n_features": len(feat)}
    out["rf_cv5x5"] = cv_eval(df[feat].fillna(0).values, y, cls, rf, rsk)
    out["rf_familyaware_cv5"] = cv_eval(df[feat].fillna(0).values, y, cls, rf, sgk)
    out["mfe_only_lr_cv5x5"] = cv_eval(df[["mfe_per_nt", "adj_mfe"]].fillna(0).values, y, cls, lr, rsk)
    out["length_only_lr_cv5x5"] = cv_eval(df[["len"]].fillna(0).values, y, cls, lr, rsk)
    # length can separate classes non-monotonically (negatives both shorter and longer),
    # which a linear model cannot see; an RF on length alone measures it properly.
    out["length_only_rf_cv5x5"] = cv_eval(df[["len"]].fillna(0).values, y, cls, rf, rsk)
    Path(a.out).write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
