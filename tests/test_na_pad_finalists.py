"""Early-confirmed known peaks have best_pad=NA; they must survive stage 12 and stage 13."""
from mirpv_ng.finalists_to_struct import _fetch_hairpin
from mirpv_ng.final_candidates import _to_int


def test_to_int_handles_na():
    assert _to_int("NA") == 0 and _to_int("") == 0 and _to_int(None) == 0 and _to_int("70") == 70


def test_fetch_hairpin_both_strands(tmp_path):
    fa = tmp_path / "g.fa"; fa.write_text(">c1\nAACCGGTTAACCGGTT\n")
    import pysam; pysam.faidx(str(fa))
    row = dict(chrom="c1", strand="+", best_hp_start0="2", best_hp_end0="8")
    assert _fetch_hairpin(str(fa), row) == "CCGGTT"
    row["strand"] = "-"
    assert _fetch_hairpin(str(fa), row) == "AACCGG"
    assert _fetch_hairpin(str(fa), dict(chrom="c1", strand="+", best_hp_start0="NA", best_hp_end0="NA")) == ""
