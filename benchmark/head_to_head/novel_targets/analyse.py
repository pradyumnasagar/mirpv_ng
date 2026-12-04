"""Do predicted targets of Novel-1 / Novel-2 move opposite to the miRNA in cervical cancer (GEO cohorts)?
Novel-1 is DOWN in SCC (paper qPCR) -> its targets expected UP; Novel-2 is UP -> targets expected DOWN."""
import pandas as pd, numpy as np
from scipy.stats import mannwhitneyu, binomtest, wilcoxon
T = pd.read_csv("seed_targets.tsv", sep="\t"); D = pd.read_csv("cervixomics_de.tsv", sep="\t").dropna(subset=["gene"])
D = D.groupby(["contrast", "gene"], as_index=False).first()
expect = {"Novel-1": +1, "Novel-2": -1}
out = []; per = []
for m, sgn in expect.items():
    sites = T[T.mirna == m]
    strong = set(sites[sites.n_8mer > 0].gene)                       # >=1 8mer site
    anyt = set(sites.gene)
    for c, g in D.groupby("contrast"):
        tg = g[g.gene.isin(strong)].log2fc; bg = g[~g.gene.isin(anyt)].log2fc
        diff = tg.median() - bg.median()
        p = mannwhitneyu(tg, bg, alternative="greater" if sgn > 0 else "less").pvalue
        per.append(dict(mirna=m, contrast=c, n_targets=len(tg), median_shift=round(diff, 4), one_sided_p=p, in_expected_direction=bool(np.sign(diff) == sgn)))
    P = pd.DataFrame([r for r in per if r["mirna"] == m])
    k = int(P.in_expected_direction.sum()); n = len(P)
    out.append(dict(mirna=m, expected="targets up in tumour" if sgn > 0 else "targets down in tumour", n_cohorts=n,
                    cohorts_in_expected_direction=k, sign_test_p=binomtest(k, n, 0.5, alternative="greater").pvalue,
                    cohorts_p_lt_0_05=int((P.one_sided_p < 0.05).sum()), median_shift_across_cohorts=round(P.median_shift.median(), 4)))
pd.DataFrame(per).to_csv("target_shift_per_cohort.tsv", sep="\t", index=False)
S = pd.DataFrame(out); S.to_csv("target_shift_summary.tsv", sep="\t", index=False); print(S.to_string(index=False))
# the two validated targets
for m, gene, sgn in (("Novel-1", "HSBP1", +1), ("Novel-2", "FBXL17", -1)):
    g = D[D.gene == gene]; k = int((np.sign(g.log2fc) == sgn).sum())
    print(f"{gene}: {k}/{len(g)} cohorts in expected direction (sign test p={binomtest(k, len(g), 0.5, alternative='greater').pvalue:.3f}); "
          f"median log2FC {g.log2fc.median():+.3f}; padj<0.05 in {int((g.padj < 0.05).sum())}")
