import csv, gzip
from mirpv_ng import read_mature as RM


def _write(tmp_path, reads, strand="+"):
    fin = tmp_path / "fin.tsv"
    with fin.open("w") as f:
        f.write("peak_id\tchrom\tstrand\tbest_hp_start0\tbest_hp_end0\tpeak_center0\tfinal_label\n")
        f.write(f"p1\tchr1\t{strand}\t1000\t1070\t1035\tKnown-Confirmed\n")
    pr = tmp_path / "placed.tsv.gz"
    with gzip.open(pr, "wt") as f:
        f.write("chrom\tstart0\tend0\tstrand\n")
        for a, b in reads:
            f.write(f"chr1\t{a}\t{b}\t{strand}\n")
    out = tmp_path / "out.tsv"
    RM.main(["--strict-finalists-tsv", str(fin), "--placed-reads", str(pr), "--out", str(out)])
    return next(csv.DictReader(out.open(), delimiter="\t"))


def test_plus_strand_5p_dominant(tmp_path):
    reads = [(1002, 1024)] * 20 + [(1002, 1023)] * 5 + [(1003, 1025)] * 3 + [(1046, 1068)] * 4
    r = _write(tmp_path, reads)
    assert r["mature_arm"] == "5p" and (r["mature_start0"], r["mature_end0"]) == ("1002", "1024")
    assert (r["star_start0"], r["star_end0"]) == ("1046", "1068") and r["confidence"] == "reads"


def test_minus_strand_arm_naming(tmp_path):
    # on '-' the right-hand (higher coordinate) arm is the 5p arm; 5' end = end0
    reads = [(1046, 1068)] * 10 + [(1045, 1068)] * 2 + [(1002, 1024)] * 3
    r = _write(tmp_path, reads, strand="-")
    assert r["mature_arm"] == "5p" and r["mature_end0"] == "1068" and r["mature_start0"] == "1046"


def test_no_reads(tmp_path):
    r = _write(tmp_path, [(5000, 5022)])
    assert r["confidence"] == "no_reads" and r["mature_arm"] == ""
