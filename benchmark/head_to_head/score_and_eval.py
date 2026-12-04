#!/usr/bin/env python3
"""Comparison D: score test_set.fa with miRPV-NG RF v1.1 (family-held-out and released) and an MFE baseline,
merge external tool predictions, and report metrics per tool."""
import json, re, sys, time, warnings
import numpy as np, pandas as pd, joblib
warnings.filterwarnings("ignore")
REL = "/home/pradyumna/work/mirpv/mirpv_ng_v1.1"
sys.path.insert(0, REL); sys.path.insert(0, REL + "/training")
import evaluate_cv as E
from mirpv_ng.features import read_fasta
from sklearn.metrics import roc_auc_score, average_precision_score, precision_score, recall_score, f1_score, matthews_corrcoef

recs = read_fasta("test_set.fa")
ids = [r[0] for r in recs]
cls = np.array(["POS" if i.startswith("POS|") else i[:2] for i in ids]); y = (cls == "POS").astype(int)

# fold of each positive (odd autosome = A) from MirGeneDB coordinates
chrom = {}
for ln in open(REL + "/refs/known/hsa_mirgene.gff"):
    if ln.startswith("#"): continue
    f = ln.split("\t")
    if f[2] == "pre_miRNA": chrom[re.search("ID=([^;]+)", f[8]).group(1)] = f[0]
fold_of = lambda c: "A" if c.replace("chr", "").isdigit() and int(c.replace("chr", "")) % 2 == 1 else "B"
fold = []
for i in ids:
    if i.startswith("POS|"): fold.append(fold_of(chrom.get(i[4:], "chrX")))
    elif i.startswith("N1"):
        m = re.search(r"orig=([^|]+)", i); fold.append(fold_of(chrom.get(m.group(1), "chrX")) if m else "AB")
    elif i.startswith("N2"): fold.append("A")       # chr5 = odd: never in model A's positives/negatives
    else: fold.append("AB")                          # N3: unseen by both -> average
fold = np.array(fold)

t0 = time.time(); df = E.featurize(recs, 16); t_feat = time.time() - t0
def score(model_path):
    m = joblib.load(model_path); X = df.reindex(columns=m["feature_cols"]).fillna(0).values
    return m["model"].predict_proba(X)[:, 1], float(m.get("decision_threshold", 0.5))
pA, thrA = score(REL + "/benchmark/heldout_models/rf_v1.1_heldoutA.pkl")
pB, thrB = score(REL + "/benchmark/heldout_models/rf_v1.1_heldoutB.pkl")
held = np.where(fold == "A", pA, np.where(fold == "B", pB, (pA + pB) / 2))
t0 = time.time(); rel, thrR = score(REL + "/models/hsa_premirna_rf_v1.1_sigmoid.pkl"); t_rel = time.time() - t0

P = {}
P["miRPV-NG v1.1 RF (family held-out)"] = (held, 0.65, "pipeline Novel-High cutoff 0.65")
P["miRPV-NG v1.1 RF (released; saw these positives)"] = (rel, 0.65, "cutoff 0.65")
P["MFE only (-mfe per nt, no training)"] = (-df["mfe_per_nt"].values, None, "no cutoff")
md = pd.read_csv("pred_mirdnn.csv", header=None, names=["id", "p"]).set_index("id").p
P["mirDNN (animal model)"] = (md.reindex(ids).values, 0.5, "cutoff 0.5")
dg = np.loadtxt("pred_deepmirgene.txt.prob")
P["deepMiRGene"] = (dg, 0.5, "cutoff 0.5 (its default call)")

P["miRe2e (pretrained hsa; centred, N-padded to 100 nt)"] = (np.loadtxt("pred_mire2e.txt"), 0.5, "cutoff 0.5; records 20-80 nt centred in a 100-nt N-padded window")

rows = []
for name, (p, thr, note) in P.items():
    r = dict(tool=name, roc_auc=roc_auc_score(y, p), pr_auc=average_precision_score(y, p))
    for b in ("N1", "N2", "N3"):
        m = (cls == "POS") | (cls == b); r[f"auc_vs_{b}"] = roc_auc_score(y[m], p[m])
    if thr is not None:
        pr = (p >= thr).astype(int); tn = ((pr == 0) & (y == 0)).sum(); fp = ((pr == 1) & (y == 0)).sum()
        r.update(cutoff=thr, precision=precision_score(y, pr, zero_division=0), recall=recall_score(y, pr),
                 specificity=tn / (tn + fp), f1=f1_score(y, pr), mcc=matthews_corrcoef(y, pr), false_pos=int(fp))
    # precision at 80% recall (threshold-free comparison)
    o = np.argsort(-p); tp = np.cumsum(y[o]); k = np.searchsorted(tp, 0.8 * y.sum()); r["precision_at_80pct_recall"] = tp[k] / (k + 1)
    r["note"] = note; rows.append(r)
R = pd.DataFrame(rows); R.to_csv("classifier_comparison.tsv", sep="\t", index=False, float_format="%.3f")
pd.set_option("display.width", 250); print(R.drop(columns=["note"]).round(3).to_string(index=False))
print(f"n_pos={y.sum()} n_neg={(1-y).sum()} buckets={dict(zip(*np.unique(cls, return_counts=True)))}; miRPV feature time {t_feat:.0f}s")
