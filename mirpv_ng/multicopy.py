"""
Multi-copy family candidates (Stage 11.5, separate report; does not change the main calls).

The main pipeline places each multi-mapping read at one locus, so a small RNA whose
reads are spread over several near-identical genomic copies (e.g. repeat-derived
miRNAs) never reaches the minimum depth at any single copy. This stage works
at family level instead:

  1. Take reads that map to 2..max_copies loci (from the Stage 1 bowtie text output).
  2. Cluster alignments into loci (same chrom/strand, starts within 5 nt), then join
     loci that share reads into families (union-find).
  3. Pool the depth over the family (distinct read ids) and check the 5' signature:
     modal read length 18-26 nt and a modal 5' end carrying >= --min-5p-frac of the reads.
  4. Fetch a window around the modal 5' end of each copy, score it with the
     v1.1 random forest and keep the best copy.
  5. Label: Multi-copy-High (best RF >= --high), Multi-copy-Possible (>= --possible), or
   Multi-copy-ReadsOnly (pooled depth >= --reads-only-depth and 5' homogeneity >= 0.8 but RF below --possible).

Families that already contain a strict finalist (main pipeline) are reported as
"AlreadyCalled" and are not new calls. Output: multicopy_families.tsv and multicopy_copies.tsv.
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
from pathlib import Path


def read_multi_alignments(bowtie_txt, max_copies):
    by_id = collections.defaultdict(list)
    with open(bowtie_txt) as f:
        for ln in f:
            p = ln.rstrip("\n").split("\t")
            if len(p) < 5:
                continue
            by_id[p[0]].append((p[2], p[1], int(p[3]), len(p[4]), p[4]))
    return {k: v for k, v in by_id.items() if 2 <= len(v) <= max_copies}


def build_families(multi, gap=5):
    pts = collections.defaultdict(list)           # (chrom,strand) -> [start]
    for alns in multi.values():
        for c, s, st, ln, _ in alns:
            pts[(c, s)].append(st)
    locus_of = {}
    for key, v in pts.items():
        v = sorted(set(v)); cid, prev = 0, None
        for x in v:
            if prev is not None and x - prev > gap:
                cid += 1
            locus_of[(key, x)] = (key[0], key[1], cid); prev = x
    parent = {}

    def find(a):
        parent.setdefault(a, a)
        while parent[a] != a:
            parent[a] = parent[parent[a]]; a = parent[a]
        return a
    for alns in multi.values():
        ls = [locus_of[((c, s), st)] for c, s, st, _, _ in alns]
        for x in ls[1:]:
            parent[find(x)] = find(ls[0])
    fam = collections.defaultdict(lambda: {"reads": set(), "loci": set(), "al": []})
    for rid, alns in multi.items():
        for c, s, st, ln, seq in alns:
            root = find(locus_of[((c, s), st)])
            fam[root]["reads"].add(rid); fam[root]["loci"].add(locus_of[((c, s), st)]); fam[root]["al"].append((c, s, st, ln, seq, locus_of[((c, s), st)]))
    return list(fam.values())


def revcomp(s):
    return s.translate(str.maketrans("ACGTUN", "TGCAAN"))[::-1]


def load_finalist_loci(path):
    out = collections.defaultdict(list)
    if not path:
        return out
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            try:
                out[(r["chrom"], r["strand"])].append((int(r["best_hp_start0"]), int(r["best_hp_end0"])))
            except (ValueError, KeyError):
                pass
    return out


def run(args):
    import pysam
    from mirpv_ng.classifier import HairpinClassifier
    clf = HairpinClassifier(model_path=args.model, species="hsa", feature_set="extended", max_hairpin_len=220,
                            max_seq_only_len=5000, window_len=100, step=20, tier1_min_pairs=18,
                            tier1_min_mfe=-15.0, tier2_enabled=True)
    G = pysam.FastaFile(args.genome_fasta)
    fin = load_finalist_loci(args.strict_finalists_tsv)
    multi = read_multi_alignments(args.bowtie_txt, args.max_copies)
    fams = build_families(multi)
    Path(args.outdir).mkdir(parents=True, exist_ok=True)
    frows, crows = [], []
    for i, F in enumerate(fams, 1):
        depth = len(F["reads"]); ncopy = len(F["loci"])
        if ncopy < 2 or ncopy > args.max_copies or depth < args.min_depth:
            continue
        lens = collections.Counter(a[3] for a in F["al"])
        mlen = lens.most_common(1)[0][0]
        if not (18 <= mlen <= 26):
            continue
        # modal 5' end per copy
        per = collections.defaultdict(list)
        for c, s, st, ln, seq, _lc in F["al"]:
            per[(c, s)].append((st, st + ln))
        # 5' homogeneity: per copy, fraction of its alignments at the modal 5' end; pooled over copies
        tot = hom = 0
        for L in F["loci"]:
            e5 = collections.Counter(a[2] if a[1] == "+" else a[2] + a[3] for a in F["al"] if a[5] == L)
            tot += sum(e5.values()); hom += max(e5.values())
        frac = hom / max(1, tot)
        # per-copy: dominant 5' end of that copy
        copies = []
        best = None
        for L in sorted(F["loci"]):
            c, s, cid = L
            cnt = collections.Counter(st for cc, ss, st, ln, _, lc in F["al"] if lc == L)
            m5 = max(cnt, key=lambda k: cnt[k])
            ln_m = mlen
            ms, me = m5, m5 + ln_m
            ws, we = ms - 60, me + 60
            ws = max(0, ws)
            if we > G.get_reference_length(c):
                continue
            seq = G.fetch(c, ws, we).upper()
            if s == "-":
                seq = revcomp(seq)
            seq = seq.replace("T", "U")
            out = clf.score_sequence_record("x", seq)
            sc = max((float(r.get("rf_score", 0) or 0) for r in out), default=0.0)
            called = any(a < we and b > ws for a, b in fin.get((c, s), []))
            copies.append(dict(family=i, chrom=c, strand=s, mature_start0=ms, mature_end0=me, window_start0=ws, window_end0=we,
                               rf_score=round(sc, 4), in_main_finalist=int(called)))
            if best is None or sc > best:
                best = sc
        if not copies:
            continue
        ncalled = sum(c["in_main_finalist"] for c in copies)
        if ncalled > 0:
            label = "AlreadyCalled"
        elif frac < args.min_5p_frac:
            label = "Reject-no-5p-signature"
        elif best >= args.high:
            label = "Multi-copy-High"
        elif best >= args.possible:
            label = "Multi-copy-Possible"
        elif depth >= args.reads_only_depth and frac >= 0.8:
            label = "Multi-copy-ReadsOnly"      # strong read signature, hairpin not supported by the classifier
        else:
            label = "Reject-low-RF"
        top_seq = collections.Counter(a[4] for a in F["al"]).most_common(1)[0][0]
        frows.append(dict(family=i, label=label, copies=ncopy, pooled_depth=depth, modal_len=mlen, modal_5p_frac=round(frac, 3),
                          best_rf=round(best, 4), top_read=top_seq, loci=";".join(f"{c['chrom']}:{c['mature_start0']+1}-{c['mature_end0']}{c['strand']}" for c in copies)))
        crows.extend(copies)
    ff = ["family", "label", "copies", "pooled_depth", "modal_len", "modal_5p_frac", "best_rf", "top_read", "loci"]
    with open(Path(args.outdir) / "multicopy_families.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=ff, delimiter="\t"); w.writeheader(); w.writerows(frows)
    cf = ["family", "chrom", "strand", "mature_start0", "mature_end0", "window_start0", "window_end0", "rf_score", "in_main_finalist"]
    with open(Path(args.outdir) / "multicopy_copies.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cf, delimiter="\t"); w.writeheader(); w.writerows(crows)
    cnt = collections.Counter(r["label"] for r in frows)
    json.dump(dict(multi_reads=len(multi), families_considered=len(frows), labels=dict(cnt)), open(Path(args.outdir) / "qc_multicopy.json", "w"))
    print(f"[multicopy] {len(multi)} multi-mapping reads, {len(frows)} families: {dict(cnt)}")
    return 0


def build_argparser():
    ap = argparse.ArgumentParser(description="Multi-copy family candidates (separate report)")
    ap.add_argument("--bowtie-txt", required=True)
    ap.add_argument("--genome-fasta", required=True)
    ap.add_argument("--model", required=True)
    ap.add_argument("--strict-finalists-tsv", default=None)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--max-copies", type=int, default=10)
    ap.add_argument("--min-depth", type=int, default=10)
    ap.add_argument("--min-5p-frac", type=float, default=0.5)
    ap.add_argument("--reads-only-depth", type=int, default=20)
    ap.add_argument("--high", type=float, default=0.65)
    ap.add_argument("--possible", type=float, default=0.274)
    return ap


def main(argv=None):
    return run(build_argparser().parse_args(argv))


if __name__ == "__main__":
    raise SystemExit(main())
