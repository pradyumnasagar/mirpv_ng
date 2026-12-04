"""Score every record of test_set.fa with the pretrained miRe2e (hsa) model.
Records are 20-80 nt, miRe2e scores fixed 100-nt windows, so each record is centred in a
100-nt window padded with N (all-zero encoding). Output: pred_mire2e.txt, one score per record, in file order."""
import sys, torch as tr, numpy as np
from Bio import SeqIO
from miRe2e import MiRe2e
from miRe2e.aux import gen_code
from miRe2e.mire2e import get_pe
tr.set_num_threads(4)
m = MiRe2e(device="cpu", pretrained="hsa"); m._eval()
recs = list(SeqIO.parse("test_set.fa", "fasta"))
L = 100; out = []
with tr.no_grad():
    for i in range(0, len(recs), 256):
        b = recs[i:i+256]; x = tr.zeros(len(b), L, 4)
        for j, r in enumerate(b):
            s = str(r.seq).upper()[:L]; p = (L - len(s)) // 2
            s = "N" * p + s + "N" * (L - len(s) - p)
            x[j] = m.preprocessor(gen_code(s))
        pe = get_pe(tr.full((len(b),), L).int(), L).float()
        sc = m.forward(x, pe)[:, 0]
        out += sc.tolist()
        print(i, len(recs), file=sys.stderr)
open("pred_mire2e.txt", "w").write("\n".join(f"{v:.6f}" for v in out) + "\n")
print(len(out), min(out), max(out), np.mean(out))
