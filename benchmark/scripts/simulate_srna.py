#!/usr/bin/env python3
"""
Simulate human small-RNA-seq libraries with a known ground truth.

Positives  : MirGeneDB v3.0 human precursors (curated, bona fide miRNA genes).
             A random 80% are "expressed"; reads mimic Dicer processing:
             dominant (mature) arm >> star arm, a few loop reads, isomiR 5'/3'
             heterogeneity and non-templated 3' A/U additions.
Decoys     : reads that real libraries contain and that cause false miRNA calls:
             - structured ncRNA fragments (tRNA, snRNA, scRNA/Y RNA, srpRNA, rRNA
               loci from RepeatMasker) incl. tRF-5/tRF-3 style fragments
             - repeat-derived piRNA-like reads (24-30 nt, 5'U bias)
             - mRNA/lncRNA-like degradation fragments over 1-3 kb regions
             - sparse random genomic background
No decoy locus lies within 2 kb of any miRBase v22 human precursor.
Reads are written untrimmed (insert + 3' adapter, 50 nt) with 0.2%/base
substitution errors, so each tool runs its own adapter trimming.
"""
import argparse, gzip, math, random, csv
from collections import defaultdict
import numpy as np
import pysam

ADAPTER = "TGGAATTCTCGGGTGCCAAGG"
COMP = str.maketrans("ACGTN", "TGCAN")
def rc(s): return s.translate(COMP)[::-1]

def parse_gff(path, types):
    out = []
    for ln in open(path):
        if ln.startswith("#") or not ln.strip(): continue
        f = ln.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] not in types: continue
        attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        out.append(dict(chrom=f[0], start=int(f[3]) - 1, end=int(f[4]), strand=f[6], type=f[2], **attrs))
    return out

def overlaps_any(index, chrom, s, e, pad=0):
    for (a, b) in index.get(chrom, []):
        if a - pad < e and s < b + pad: return True
    return False

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genome", required=True)
    ap.add_argument("--mirgenedb-gff", required=True)
    ap.add_argument("--mirbase-gff", required=True)
    ap.add_argument("--rmsk-bed", required=True)
    ap.add_argument("--n-reads", type=int, default=5_000_000)
    ap.add_argument("--seed", type=int, default=1, help="seed for which loci exist/are expressed (shared by replicates)")
    ap.add_argument("--rep-seed", type=int, default=1, help="seed for replicate-level noise and read sampling")
    ap.add_argument("--expressed-frac", type=float, default=0.8)
    ap.add_argument("--out-prefix", required=True)
    a = ap.parse_args()

    R = random.Random(a.seed); NR = np.random.default_rng(a.seed)
    fa = pysam.FastaFile(a.genome)
    chroms = {c: fa.get_reference_length(c) for c in fa.references if c != "chrM"}

    # ---------- positives ----------
    gff = parse_gff(a.mirgenedb_gff, {"pre_miRNA", "miRNA"})
    pres = {g["ID"]: g for g in gff if g["type"] == "pre_miRNA"}
    arms = defaultdict(list)
    for g in gff:
        if g["type"] != "miRNA": continue
        pid = g["ID"].rsplit("_", 1)[0] + "_pre"
        if pid in pres: arms[pid].append(g)
    mirbase = parse_gff(a.mirbase_gff, {"miRNA_primary_transcript"})
    mb_index = defaultdict(list)
    for g in mirbase: mb_index[g["chrom"]].append((g["start"], g["end"]))

    loci = []  # dicts: id, cls, chrom, start, end, strand, weight, sampler
    pre_ids = sorted(p for p in pres if pres[p]["chrom"] in chroms)
    for pid in pre_ids:
        p = pres[pid]; ar = arms.get(pid, [])
        expressed = R.random() < a.expressed_frac
        loci.append(dict(id=pid, cls="miRNA", chrom=p["chrom"], start=p["start"], end=p["end"],
                         strand=p["strand"], expressed=expressed, arms=ar,
                         base=float(NR.lognormal(math.log(300), 2.5)) if expressed else 0.0))
    # ---------- decoys ----------
    def far_from_mirna(c, s, e): return not overlaps_any(mb_index, c, s, e, pad=2000)
    rm = defaultdict(list)
    for ln in open(a.rmsk_bed):
        f = ln.split("\t")
        if f[0] not in chroms: continue
        rm[f[3]].append((f[0], int(f[1]), int(f[2]), f[5]))
    def pick(cls_list, n, minlen, maxlen):
        pool = [x for c in cls_list for x in rm.get(c, []) if minlen <= x[2] - x[1] <= maxlen]
        R.shuffle(pool); got = []
        for c, s, e, st in pool:
            if len(got) >= n: break
            if far_from_mirna(c, s, e): got.append((c, s, e, st))
        return got
    for (c, s, e, st) in pick(["tRNA"], 500, 60, 100):
        loci.append(dict(id=f"tRNA:{c}:{s}", cls="tRNA", chrom=c, start=s, end=e, strand=st, expressed=True,
                         base=float(NR.lognormal(math.log(400), 1.6))))
    for (c, s, e, st) in pick(["snRNA", "scRNA", "srpRNA", "rRNA"], 400, 70, 400):
        loci.append(dict(id=f"ncRNA:{c}:{s}", cls="other_ncRNA", chrom=c, start=s, end=e, strand=st, expressed=True,
                         base=float(NR.lognormal(math.log(150), 1.5))))
    for (c, s, e, st) in pick(["LINE", "LTR", "SINE", "DNA"], 3000, 300, 6000):
        loci.append(dict(id=f"rep:{c}:{s}", cls="repeat_piRNA_like", chrom=c, start=s, end=e, strand=st, expressed=True,
                         base=float(NR.lognormal(math.log(100), 1.5))))
    clist = list(chroms); cw = np.array([chroms[c] for c in clist], float); cw /= cw.sum()
    n_deg = 0
    while n_deg < 50000:
        c = clist[NR.choice(len(clist), p=cw)]; L = R.randint(1000, 3000); s = R.randint(0, chroms[c] - L - 1)
        seq = fa.fetch(c, s, s + L).upper()
        if seq.count("N") > 0 or not far_from_mirna(c, s, s + L): continue
        loci.append(dict(id=f"deg:{c}:{s}", cls="degradation", chrom=c, start=s, end=s + L,
                         strand=R.choice("+-"), expressed=True, base=float(NR.lognormal(math.log(60), 2.0))))
        n_deg += 1

    # ---------- replicate-level expression & allocation ----------
    RR = random.Random(a.rep_seed * 7919 + a.seed); NRR = np.random.default_rng(a.rep_seed * 7919 + a.seed)
    frac = {"miRNA": 0.79, "tRNA": 0.15, "other_ncRNA": 0.05, "repeat_piRNA_like": 0.005, "degradation": 0.005}
    n_noise = int(a.n_reads * 0.02)
    by = defaultdict(list)
    for L in loci:
        if L["expressed"] and L["base"] > 0:
            L["w"] = L["base"] * float(NRR.lognormal(0, 0.3)); by[L["cls"]].append(L)
        else:
            L["w"] = 0.0
    for cls, lst in by.items():
        tot = sum(x["w"] for x in lst); n_cls = int(a.n_reads * frac[cls])
        counts = NRR.multinomial(n_cls, [x["w"] / tot for x in lst])
        for x, k in zip(lst, counts): x["n"] = int(k)
    for L in loci: L.setdefault("n", 0)

    def gseq(c, s, e, st):
        s = max(0, s); e = min(chroms[c], e)
        q = fa.fetch(c, s, e).upper()
        return rc(q) if st == "-" else q

    def frag(c, s, e, st, length):
        """fragment of [s,e) of given length at random position, transcript orientation"""
        if e - s <= length: return gseq(c, s, e, st)
        o = RR.randint(0, e - s - length)
        return gseq(c, s + o, s + o + length, st)

    reads = []  # (insert, locus_id)
    def emit(seq, lid):
        if 16 <= len(seq) <= 40 and "N" not in seq: reads.append((seq, lid))

    for L in loci:
        n = L["n"]
        if n == 0: continue
        c, s, e, st = L["chrom"], L["start"], L["end"], L["strand"]
        if L["cls"] == "miRNA":
            ar = L["arms"]
            mature = [x for x in ar if not x["ID"].endswith("*")]
            star = [x for x in ar if x["ID"].endswith("*")]
            if not mature and ar: mature, star = [ar[0]], ar[1:]
            if not ar:  # fall back: 22-nt arms at the precursor ends
                mature = [dict(start=s, end=s + 22)] if st == "+" else [dict(start=e - 22, end=e)]
                star = []
            star_frac = float(NRR.beta(2, 10)) if star else 0.0
            loop_frac = 0.01
            n_star = int(round(n * star_frac)); n_loop = int(round(n * loop_frac)); n_mat = max(0, n - n_star - n_loop)
            for arm, k in ((mature[0], n_mat), (star[0] if star else None, n_star)):
                if arm is None or k == 0: continue
                for _ in range(k):
                    o5 = RR.choices([-1, 0, 1], [0.075, 0.85, 0.075])[0]
                    o3 = RR.choices([-2, -1, 0, 1, 2], [0.1, 0.2, 0.4, 0.2, 0.1])[0]
                    if st == "+": q = gseq(c, arm["start"] + o5, arm["end"] + o3, st)
                    else: q = gseq(c, arm["start"] - o3, arm["end"] - o5, st)
                    if RR.random() < 0.05: q = q + "".join(RR.choice("AT") for _ in range(RR.randint(1, 2)))
                    emit(q, L["id"])
            if n_loop and len(ar) >= 2:
                ls = min(x["end"] for x in ar); le = max(x["start"] for x in ar)
                if le - ls >= 10:
                    for _ in range(n_loop): emit(frag(c, ls - 3, le + 3, st, RR.randint(18, 24)), L["id"])
        elif L["cls"] == "tRNA":
            for _ in range(n):
                t = RR.random(); ln = RR.randint(18, 35)
                if t < 0.45: q = gseq(c, s, s + ln, st) if st == "+" else gseq(c, e - ln, e, st)      # tRF-5 / 5' half
                elif t < 0.8: q = gseq(c, e - ln, e, st) if st == "+" else gseq(c, s, s + ln, st)     # tRF-3
                else: q = frag(c, s, e, st, ln)
                emit(q, L["id"])
        elif L["cls"] == "other_ncRNA":
            # a few dominant processing products per locus + random fragments
            hot = [(RR.randint(0, max(0, e - s - 30)), RR.randint(18, 30)) for _ in range(3)]
            for _ in range(n):
                if RR.random() < 0.6:
                    o, ln = RR.choice(hot); q = gseq(c, s + o, s + o + ln, st) if st == "+" else gseq(c, e - o - ln, e - o, st)
                else: q = frag(c, s, e, st, RR.randint(18, 32))
                emit(q, L["id"])
        elif L["cls"] == "repeat_piRNA_like":
            for _ in range(n):
                q = frag(c, s, e, st, RR.randint(24, 30))
                if q and RR.random() < 0.7: q = "T" + q[1:]
                emit(q, L["id"])
        else:  # degradation
            for _ in range(n): emit(frag(c, s, e, st, RR.randint(18, 30)), L["id"])
    # sparse genomic noise
    k = 0
    while k < n_noise:
        cc = clist[NRR.choice(len(clist), p=cw)]; ln = RR.randint(18, 30); p0 = RR.randint(0, chroms[cc] - ln - 1)
        q = fa.fetch(cc, p0, p0 + ln).upper()
        if "N" in q: continue
        emit(q if RR.random() < 0.5 else rc(q), "noise"); k += 1

    RR.shuffle(reads)
    nt = "ACGT"; per_locus = defaultdict(int)
    with gzip.open(a.out_prefix + ".fastq.gz", "wt", compresslevel=3) as fq:
        for i, (ins, lid) in enumerate(reads):
            per_locus[lid] += 1
            q = list(ins)
            for j in range(len(q)):
                if RR.random() < 0.002: q[j] = RR.choice([b for b in nt if b != q[j]])
            r = "".join(q) + ADAPTER
            r = (r + "".join(RR.choice(nt) for _ in range(max(0, 50 - len(r)))))[:50]
            fq.write(f"@r{i}\n{r}\n+\n{'I' * 50}\n")
    with open(a.out_prefix + ".truth.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["locus_id", "class", "chrom", "start0", "end0", "strand", "expressed", "n_reads"])
        for L in loci:
            w.writerow([L["id"], L["cls"], L["chrom"], L["start"], L["end"], L["strand"], int(L["expressed"]), per_locus.get(L["id"], 0)])
    print(f"wrote {len(reads)} reads; miRNA loci={sum(1 for L in loci if L['cls']=='miRNA')}, "
          f"expressed={sum(1 for L in loci if L['cls']=='miRNA' and L['expressed'])}, "
          f"with>=10 reads={sum(1 for L in loci if L['cls']=='miRNA' and per_locus.get(L['id'],0)>=10)}")

if __name__ == "__main__":
    main()
