import json, time, urllib.request, csv, sys
U = "https://cervixomics-production.up.railway.app"
get = lambda p: json.load(urllib.request.urlopen(U + p, timeout=120))
contrasts = {}
for g in ("HSBP1", "FBXL17", "PTEN", "TP53"):
    for r in get(f"/api/gene/{g}")["de_results"]:
        contrasts[r["contrast"]["id"]] = r["contrast"]["name"]
print(len(contrasts), "contrasts", flush=True)
with open("cervixomics_de.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t"); w.writerow(["contrast", "gene", "log2fc", "pvalue", "padj", "base_mean"])
    for cid, name in contrasts.items():
        off, n = 0, 0
        while True:
            d = get(f"/api/contrast/{cid}?limit=500&offset={off}")
            for r in d["results"]:
                w.writerow([name, (r.get("gene") or {}).get("symbol"), r["log2fc"], r["pvalue"], r["padj"], r["base_mean"]]); n += 1
            off += 500
            if off >= d["total"] or not d["results"]: break
            time.sleep(0.3)
        print(name, n, flush=True)
