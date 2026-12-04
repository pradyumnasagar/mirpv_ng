"""Accuracy of the mature-miRNA ranker on MirGeneDB human precursors (dominant mature arm known)."""
import re, sys, json, collections, numpy as np, pysam
from multiprocessing import Pool
sys.path.insert(0, "/home/pradyumna/work/mirpv/mirpv_ng_v1.1")
from mirpv_ng.mature_model import MatureRanker
R = "/home/pradyumna/work/mirpv/mirpv_ng_v1.1"
fa = pysam.FastaFile("/home/pradyumna/work/mirpv/speed_and_benchmark/refs/hg38.main.fa")
comp = str.maketrans("ACGT", "TGCA")
def get(c, s, e, st):
    q = fa.fetch(c, s, e).upper(); q = q.translate(comp)[::-1] if st == "-" else q
    return q.replace("T", "U")
pre, arms = {}, collections.defaultdict(list)
for l in open(R + "/refs/known/hsa_mirgene.gff"):
    if l.startswith("#"): continue
    f = l.rstrip().split("\t"); i = re.search("ID=([^;]+)", f[8]).group(1)
    rec = (f[0], int(f[3]) - 1, int(f[4]), f[6])
    if f[2] == "pre_miRNA": pre[i] = rec
    elif f[2] == "miRNA": arms[i.rsplit("_", 1)[0] + "_pre"].append((i, rec))
# miRBase stem-loop coordinates for the same genes (via MI alias)
mi2pre = {}
for l in open(R + "/refs/known/hsa_mirgene.gff"):
    m = re.search(r"ID=([^;]+_pre);Alias=(MI\d+)", l)
    if m: mi2pre[m.group(2)] = m.group(1)
mb = {}
for l in open(R + "/refs/known/hsa_mirbase.gff3"):
    f = l.rstrip().split("\t")
    if len(f) > 8 and f[2] == "miRNA_primary_transcript":
        a = dict(x.split("=", 1) for x in f[8].split(";"))
        if a["ID"] in mi2pre: mb[mi2pre[a["ID"]]] = (f[0], int(f[3]) - 1, int(f[4]), f[6])
def local5(region, mat):  # 0-based start of mature within region (transcript orientation)
    c, s, e, st = region; _, ms, me, _ = mat
    return ms - s if st == "+" else e - me
jobs = []
for pid, (c, s, e, st) in pre.items():
    dom = [x for x in arms[pid] if not x[0].endswith("*")]
    if len(dom) != 1: continue
    mid, mrec = dom[0]; arm = "5p" if mid.endswith("5p") else "3p"
    jobs.append((pid, "MirGeneDB precursor", get(c, s, e, st), local5(pre[pid], mrec), mrec[2] - mrec[1], arm))
    if pid in mb and mb[pid][3] == st:
        jobs.append((pid, "miRBase stem-loop", get(*mb[pid]), local5(mb[pid], mrec), mrec[2] - mrec[1], arm))
rk = MatureRanker.load(R + "/models/hsa_mature_xgbrank_len18_26_v4.pkl")
def run(j):
    pid, kind, seq, t5, tlen, arm = j
    try:
        p = rk.predict_top1(seq, lengths=(18, 19, 20, 21, 22, 23, 24), max_per_arm=40, min_paired_context=4, loop_buffer=0,
                            fallback_loop_buffer=10, fallback_max_per_arm=160, fallback_min_paired_context=0)
    except Exception:
        p = None
    if not p: return (kind, None, None, None)
    d = p["start"] - t5
    return (kind, p["arm"] == arm, d, p["mature_seq"])
res = [run(j) for j in jobs]   # serial: xgboost + fork() deadlocked in a Pool
out = {}
for kind in ("MirGeneDB precursor", "miRBase stem-loop"):
    r = [x for x in res if x[0] == kind]; n = len(r); ok = [x for x in r if x[1] is not None]
    d = np.array([abs(x[2]) for x in ok]); armok = np.array([x[1] for x in ok])
    out[kind] = dict(n=n, predicted=len(ok), dominant_arm_correct=round(armok.mean(), 3),
                     five_prime_exact=round(float((d == 0).sum()) / n, 3), within_1nt=round(float((d <= 1).sum()) / n, 3),
                     within_2nt=round(float((d <= 2).sum()) / n, 3))
print(json.dumps(out, indent=1)); json.dump(out, open("/home/pradyumna/work/mirpv/speed_and_benchmark/mature_eval/mature_metrics_v4.json", "w"), indent=1)
