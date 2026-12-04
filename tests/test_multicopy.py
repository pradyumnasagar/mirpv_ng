from mirpv_ng import multicopy as MC


def test_families_pool_copies_and_isomirs(tmp_path):
    f = tmp_path / "b.txt"
    rows = []
    for i in range(12):   # one read family at three copies, with a 1-nt shifted isomiR
        st = 0 if i % 4 else 1
        for c, p in (("chr1", 1000), ("chr2", 5000), ("chr3", 9000)):
            rows.append(f"r{i}\t+\t{c}\t{p + st}\tACGTACGTACGTACGTAC\tIIII\t0\t")
    rows.append("u1\t+\tchr9\t100\tACGTACGTACGTACGTAC\tIIII\t0\t")   # unique read: ignored
    f.write_text("\n".join(rows) + "\n")
    multi = MC.read_multi_alignments(str(f), 10)
    assert len(multi) == 12
    fams = MC.build_families(multi)
    assert len(fams) == 1 and len(fams[0]["loci"]) == 3 and len(fams[0]["reads"]) == 12


def test_reads_over_max_copies_are_ignored(tmp_path):
    f = tmp_path / "b.txt"
    f.write_text("".join(f"r\t+\tchr{i}\t100\tACGTACGTACGTACGTAC\tI\t0\t\n" for i in range(12)))
    assert MC.read_multi_alignments(str(f), 10) == {}
