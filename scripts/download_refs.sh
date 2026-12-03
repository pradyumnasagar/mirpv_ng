#!/usr/bin/env bash
# Download hg38 (Ensembl GRCh38 primary, main chromosomes renamed chr*), build the bowtie1 index,
# and fetch the UCSC RepeatMasker track as a BED of repeat classes. Needs ~5 GB and ~1 h.
set -eo pipefail
REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd); G=$REPO/refs/genome; mkdir -p $G; cd $G
T=${1:-8}
if [[ ! -s hg38.main.fa ]]; then
  curl -fL -o primary.fa.gz https://ftp.ensembl.org/pub/release-116/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz
  gunzip -c primary.fa.gz | python3 -c "
import sys
keep={str(i) for i in range(1,23)}|{'X','Y','MT'}; out=False
for ln in sys.stdin:
    if ln.startswith('>'):
        n=ln[1:].split()[0]; out=n in keep
        if out: sys.stdout.write('>chr'+('M' if n=='MT' else n)+'\n')
    elif out: sys.stdout.write(ln)" > hg38.main.fa
  rm -f primary.fa.gz; samtools faidx hg38.main.fa
fi
[[ -s hg38main.1.ebwt || -s hg38main.1.ebwtl ]] || bowtie-build --threads $T hg38.main.fa hg38main
if [[ ! -s hg38.rmsk.repClass.bed ]]; then
  curl -fL https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz | gunzip -c | \
    awk -F'\t' 'BEGIN{OFS="\t"}{print $6,$7,$8,$12,0,$10,$11,$13}' | sort -k1,1 -k2,2n > hg38.rmsk.repClass.bed
fi
echo "refs ready in $G"
