"""Evaluate read-based mature calls (and the structure-only ranker) against MirGeneDB dominant matures."""
import sys, csv, re, json, glob, collections, subprocess
sys.path.insert(0, "/home/pradyumna/work/mirpv/mirpv_ng_v1.1")
import mirpv_ng.read_mature as RM
R = "/home/pradyumna/work/mirpv/mirpv_ng_v1.1"
mat = collections.defaultdict(list)   # (chrom,strand) -> [(5p genomic, arm, id)]
for l in open(R + "/refs/known/hsa_mirgene.gff"):
    if l.startswith("#"): continue
    f = l.rstrip().split("\t")
    if f[2] != "miRNA": continue
    i = re.search("ID=([^;]+)", f[8]).group(1)
    s0, e0, st = int(f[3]) - 1, int(f[4]), f[6]
    mat[(f[0], st)].append(dict(id=i, dom=not i.endswith("*"), five=s0 if st == "+" else e0 - 1, s=s0, e=e0))
def evaluate(run_dirs, tag):
    res = collections.Counter(); n = 0
    for d in run_dirs:
        out = f"{d}/11/mature_reads.tsv"
        RM.main(["--strict-finalists-tsv", f"{d}/11/strict_finalists.tsv", "--placed-reads", f"{d}/01/placed_reads.tsv.gz", "--out", out])
        for r in csv.DictReader(open(out), delimiter="\t"):
            if r["confidence"] != "reads": continue
            c, st = r["chrom"], r["strand"]; hs, he = int(r["hairpin_start0"]), int(r["hairpin_end0"])
            truth = [m for m in mat[(c, st)] if m["s"] < he + 20 and m["e"] > hs - 20]
            dom = [m for m in truth if m["dom"]]
            if len(dom) != 1: continue                          # only loci with one annotated dominant mature
            n += 1; t = dom[0]
            ms, me = int(r["mature_start0"]), int(r["mature_end0"])
            five = ms if st == "+" else me - 1
            arm_ok = abs(five - t["five"]) <= 30 and not any(abs(five - m["five"]) < abs(five - t["five"]) for m in truth if not m["dom"])
            d5 = abs(five - t["five"])
            res["arm_correct"] += arm_ok; res["exact"] += d5 == 0; res["pm1"] += d5 <= 1; res["pm2"] += d5 <= 2
    return {k: round(v / n, 3) for k, v in res.items()} | {"n_loci": n, "data": tag}
sim = sorted(glob.glob("/home/pradyumna/work/mirpv/speed_and_benchmark/benchmark/runs/re_known_rep[123]"))
cer = sorted(d for d in glob.glob("/home/pradyumna/work/mirpv/speed_and_benchmark/realdata/cervical/mirpv_*") if glob.glob(d + "/01/placed_reads.tsv.gz") and glob.glob(d + "/11/strict_finalists.tsv"))
out = [evaluate(sim, "simulated (3 libraries)"), evaluate(cer, f"cervical real ({len(cer)} libraries, loci pooled)")]
print(json.dumps(out, indent=1)); json.dump(out, open("/home/pradyumna/work/mirpv/speed_and_benchmark/mature_eval/read_mature_metrics.json", "w"), indent=1)
