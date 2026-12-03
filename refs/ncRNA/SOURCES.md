# hsa_structured_rna.fa — sources (built 2026-12-03)

Used as N3 ("confusable structured RNA decoys") by training/build_negatives_v2.py.

| Class | Source | Version / file |
|---|---|---|
| tRNA | GtRNAdb, Homo sapiens GRCh38/hg38 | https://gtrnadb.ucsc.edu/genomes/eukaryota/Hsapi38/hg38-tRNAs.tar.gz (archive dated 2019-09-03), file `hg38-filtered-tRNAs.fa` (high-confidence set) |
| snoRNA (incl. scaRNA), snRNA, rRNA | Ensembl release 116, GRCh38 | https://ftp.ensembl.org/pub/current_fasta/homo_sapiens/ncrna/Homo_sapiens.GRCh38.ncrna.fa.gz, selected by `transcript_biotype` |

Filters: exact duplicates removed; any sequence sharing an exact 20-nt substring with a MirGeneDB v3.0 human precursor (data/train/hsa_mirgene_premirna.fa) or a miRBase v22 human hairpin was removed (miRNA-host snoRNAs etc. must never be labelled negative). Header format: `>{class}|{source id}`.
