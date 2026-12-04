# Novel-1 and Novel-2: target genes in public cervical cancer cohorts (CervixOmics)

Data: CervixOmics portal (tumour vs normal differential expression for 14 GEO comparisons from 13 cohorts; TCGA-CESC FPKM: 306 tumours, 3 normals). Retrieved 2026-12-04.
Mature sequences (TaqMan designs in the manuscript): Novel-1 `AUCCUGCCGACUAUGCCA` (seed 2–8 UCCUGCC); Novel-2 `CUUGGAGAGAGAGAGCAA` (seed UUGGAGA).
Expected direction (manuscript qPCR): Novel-1 down in SCC, so its targets should go up; Novel-2 up in SCC, so its targets should go down.

## Validated targets

| Gene (miRNA) | Site in longest 3′UTR (TargetScan 8 human UTRs) | GEO cohorts in expected direction | GEO cohorts with padj < 0.05 | Median log2FC across cohorts | TCGA median FPKM, tumour vs normal (n = 306 vs 3) |
|---|---|---|---|---|---|
| HSBP1 (Novel-1), expected up | 2 × 7mer-m8, 1 × 7mer-A1 | 8 / 14 (sign test p = 0.40) | 0 | +0.016 | 15.7 vs 11.9 (higher) |
| FBXL17 (Novel-2), expected down | 1 × 8mer | **9 / 11 (p = 0.033)** | 0 | −0.360 | 2.6 vs 3.9 (lower) |

## All predicted targets

Targets were defined as genes with at least one 8mer site (Novel-1: 1,173 genes; Novel-2: 1,317 genes). In each cohort, their log2FC was compared with genes that have no site.

| miRNA | Cohorts where targets shift in the expected direction | Cohorts individually significant (one-sided p < 0.05) | Composition-matched random sites giving as many cohorts |
|---|---|---|---|
| Novel-1 (targets up) | 3–6 / 14 | 1 | 83% of random sites |
| Novel-2 (targets down) | 11 / 14 | 7 | 51% of random sites |

## Reading

- **FBXL17** is consistently lower in cervical tumours: 9 of 11 GEO cohorts and TCGA. This agrees with the manuscript's qPCR result, although no single cohort reaches padj < 0.05.
- **HSBP1** shows no consistent change across GEO cohorts. The higher TCGA median rests on only 3 normal samples.
- **Genome-wide target sets give no miRNA-specific signal.** The downward shift of Novel-2's seed-matched targets is just as common for shuffled sites with the same base composition, so it reflects UTR composition rather than Novel-2 activity. These novel miRNAs are not profiled in these mRNA cohorts, so a direct miRNA–target anticorrelation cannot be tested here.

Suggested manuscript text: "Because TCGA-CESC includes only three normal samples, we also examined the two validated targets in 13 independent GEO cohorts (CervixOmics). FBXL17 was lower in tumours in 9 of 11 cohorts (sign test p = 0.033) and in TCGA, consistent with our qPCR data. HSBP1 showed no consistent change (8 of 14 cohorts; no cohort significant)."

Files: `seed_targets.tsv` (all seed-match targets), `cervixomics_de.tsv` (downloaded DE), `target_shift_per_cohort.tsv`, `target_shift_summary.tsv`, `analyse.py`, `fetch_de.py`.
