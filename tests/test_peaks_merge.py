# tests/test_peaks_merge.py
from __future__ import annotations
import tempfile, csv, json
from pathlib import Path
from mirpv_ng.peaks_merge import load_peaks, merge_peaks, run_peaks_merge

def make_peaks_known(path, rows):
    """Write a minimal peaks.known.tsv."""
    cols = ["peak_id","sample_id","chrom","strand","peak_center0",
            "best_hp_start0","best_hp_end0","best_rf_score","known_status","repeat_class"]
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow(r)

def test_load_peaks_single_file():
    with tempfile.TemporaryDirectory() as tmp:
        tsv = Path(tmp) / "sample1.tsv"
        make_peaks_known(tsv, [
            {"peak_id":"p1","sample_id":"s1","chrom":"chr1","strand":"+",
             "peak_center0":"100","best_hp_start0":"50","best_hp_end0":"130",
             "best_rf_score":"0.82","known_status":"Known-Confirmed","repeat_class":"None"},
        ])
        peaks = load_peaks(tsv)
        assert len(peaks) == 1
        assert peaks[0].peak_id == "p1"
        assert peaks[0].sample_id == "s1"

def test_overlap_50pc_required():
    """Two hairpins overlapping >=50% of shorter should merge."""
    with tempfile.TemporaryDirectory() as tmp:
        tsv1 = Path(tmp) / "s1.tsv"; tsv2 = Path(tmp) / "s2.tsv"
        make_peaks_known(tsv1, [
            {"peak_id":"p1","sample_id":"s1","chrom":"chr1","strand":"+",
             "peak_center0":"100","best_hp_start0":"50","best_hp_end0":"130",
             "best_rf_score":"0.82","known_status":"Known-Confirmed","repeat_class":"None"},
        ])
        make_peaks_known(tsv2, [
            {"peak_id":"p2","sample_id":"s2","chrom":"chr1","strand":"+",
             "peak_center0":"102","best_hp_start0":"80","best_hp_end0":"150",
             "best_rf_score":"0.70","known_status":"Known-Atypical","repeat_class":"None"},
        ])
        peaks = load_peaks(tsv1) + load_peaks(tsv2)
        groups = merge_peaks(peaks, overlap_frac=0.5)
        # overlap: min(130,150)-max(50,80) = 130-80=50; shorter len=min(80,70)=70; 50/70=0.714>=0.5 -> merge
        assert len(groups) == 1
        g = groups[0]
        assert g.is_merged
        assert len(g.also_seen) == 1
        assert g.also_seen[0].sample_id == "s2"
        assert g.also_seen[0].rf_score == 0.70

def test_no_overlap_no_merge():
    """Hairpins far apart remain singletons."""
    with tempfile.TemporaryDirectory() as tmp:
        tsv1 = Path(tmp) / "s1.tsv"; tsv2 = Path(tmp) / "s2.tsv"
        make_peaks_known(tsv1, [
            {"peak_id":"p1","sample_id":"s1","chrom":"chr1","strand":"+",
             "peak_center0":"100","best_hp_start0":"50","best_hp_end0":"130",
             "best_rf_score":"0.82","known_status":"Known-Confirmed","repeat_class":"None"},
        ])
        make_peaks_known(tsv2, [
            {"peak_id":"p2","sample_id":"s2","chrom":"chr1","strand":"+",
             "peak_center0":"500","best_hp_start0":"400","best_hp_end0":"500",
             "best_rf_score":"0.90","known_status":"Unknown","repeat_class":"None"},
        ])
        peaks = load_peaks(tsv1) + load_peaks(tsv2)
        groups = merge_peaks(peaks, overlap_frac=0.5)
        assert len(groups) == 2
        assert all(g.is_merged == False for g in groups)

def test_three_samples_merge():
    """Three overlapping samples merge into one group."""
    with tempfile.TemporaryDirectory() as tmp:
        tsv1 = Path(tmp) / "s1.tsv"; tsv2 = Path(tmp) / "s2.tsv"; tsv3 = Path(tmp) / "s3.tsv"
        make_peaks_known(tsv1, [
            {"peak_id":"p1","sample_id":"s1","chrom":"chr1","strand":"+",
             "peak_center0":"100","best_hp_start0":"50","best_hp_end0":"130",
             "best_rf_score":"0.75","known_status":"Known-Confirmed","repeat_class":"None"},
        ])
        make_peaks_known(tsv2, [
            {"peak_id":"p2","sample_id":"s2","chrom":"chr1","strand":"+",
             "peak_center0":"105","best_hp_start0":"70","best_hp_end0":"135",
             "best_rf_score":"0.88","known_status":"Known-Atypical","repeat_class":"None"},
        ])
        make_peaks_known(tsv3, [
            {"peak_id":"p3","sample_id":"s3","chrom":"chr1","strand":"+",
             "peak_center0":"110","best_hp_start0":"60","best_hp_end0":"140",
             "best_rf_score":"0.65","known_status":"Unknown","repeat_class":"None"},
        ])
        peaks = load_peaks(tsv1) + load_peaks(tsv2) + load_peaks(tsv3)
        groups = merge_peaks(peaks, overlap_frac=0.5)
        assert len(groups) == 1
        g = groups[0]
        assert g.is_merged
        assert g.n_samples == 3
        assert len(g.also_seen) == 2  # s2 and s3 as also_seen, s1 is primary (best score=0.88 is s2)
        assert g.best_rf_score == 0.88  # s2 is best

def test_different_chrom_no_merge():
    """Different chromosomes never merge."""
    with tempfile.TemporaryDirectory() as tmp:
        tsv1 = Path(tmp) / "s1.tsv"; tsv2 = Path(tmp) / "s2.tsv"
        make_peaks_known(tsv1, [
            {"peak_id":"p1","sample_id":"s1","chrom":"chr1","strand":"+",
             "peak_center0":"100","best_hp_start0":"50","best_hp_end0":"130",
             "best_rf_score":"0.82","known_status":"Known-Confirmed","repeat_class":"None"},
        ])
        make_peaks_known(tsv2, [
            {"peak_id":"p2","sample_id":"s2","chrom":"chr2","strand":"+",
             "peak_center0":"100","best_hp_start0":"50","best_hp_end0":"130",
             "best_rf_score":"0.90","known_status":"Unknown","repeat_class":"None"},
        ])
        peaks = load_peaks(tsv1) + load_peaks(tsv2)
        groups = merge_peaks(peaks, overlap_frac=0.5)
        assert len(groups) == 2

def test_different_strand_no_merge():
    """Plus and minus strand same chr do not merge."""
    with tempfile.TemporaryDirectory() as tmp:
        tsv1 = Path(tmp) / "s1.tsv"; tsv2 = Path(tmp) / "s2.tsv"
        make_peaks_known(tsv1, [
            {"peak_id":"p1","sample_id":"s1","chrom":"chr1","strand":"+",
             "peak_center0":"100","best_hp_start0":"50","best_hp_end0":"130",
             "best_rf_score":"0.82","known_status":"Known-Confirmed","repeat_class":"None"},
        ])
        make_peaks_known(tsv2, [
            {"peak_id":"p2","sample_id":"s2","chrom":"chr1","strand":"-",
             "peak_center0":"100","best_hp_start0":"50","best_hp_end0":"130",
             "best_rf_score":"0.90","known_status":"Unknown","repeat_class":"None"},
        ])
        peaks = load_peaks(tsv1) + load_peaks(tsv2)
        groups = merge_peaks(peaks, overlap_frac=0.5)
        assert len(groups) == 2