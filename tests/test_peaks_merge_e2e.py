from __future__ import annotations
import tempfile, csv, json
from pathlib import Path
from mirpv_ng.peaks_merge import run_peaks_merge

def make_peaks_known(path, rows):
    cols = ["peak_id","sample_id","chrom","strand","peak_center0",
            "best_hp_start0","best_hp_end0","best_rf_score","known_status",
            "repeat_class","depth_raw","cpm","island_id","anchor_type"]
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)

class Args:
    def __init__(self, peaks_files, outdir, overlap_frac=0.5):
        self.peaks_files = peaks_files
        self.outdir = outdir
        self.overlap_frac = overlap_frac

def test_e2e_full_flow():
    """Run full CLI pipeline: 2 samples, 1 merge group, verify all output fields."""
    with tempfile.TemporaryDirectory() as tmp:
        outdir = Path(tmp) / "out"
        s1 = Path(tmp) / "s1.tsv"; s2 = Path(tmp) / "s2.tsv"

        make_peaks_known(s1, [
            {"peak_id":"s1_peak1","sample_id":"sample_A","chrom":"chr22","strand":"+",
             "peak_center0":"41234506","best_hp_start0":"41234450","best_hp_end0":"41234580",
             "best_rf_score":"0.82","known_status":"Known-Confirmed",
             "repeat_class":"None","depth_raw":"50","cpm":"12.3",
             "island_id":"isl1","anchor_type":"5p"},
        ])
        make_peaks_known(s2, [
            {"peak_id":"s2_peak1","sample_id":"sample_B","chrom":"chr22","strand":"+",
             "peak_center0":"41234515","best_hp_start0":"41234460","best_hp_end0":"41234570",
             "best_rf_score":"0.91","known_status":"Known-Confirmed",
             "repeat_class":"None","depth_raw":"38","cpm":"9.8",
             "island_id":"isl2","anchor_type":"5p"},
        ])

        rc = run_peaks_merge(Args([str(s1), str(s2)], str(outdir), 0.5))
        assert rc == 0
        assert (outdir / "peaks.merged.tsv").exists()
        assert (outdir / "qc_stage10_5.json").exists()

        # Verify merged record
        with (outdir / "peaks.merged.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        assert len(rows) == 1
        r = rows[0]
        # Primary = best-scoring (sample_B, rf=0.91)
        assert r["peak_id"] == "s2_peak1", f"got {r['peak_id']}"
        assert r["sample_id"] == "sample_B"
        assert r["best_rf_score"] == "0.91"
        assert r["n_samples"] == "2"
        assert r["merge_decision"] == "merged"
        assert "sample_A:0.820000" in r["also_seen_in"]
        assert "s1_peak1" in r["merged_from"] and "s2_peak1" in r["merged_from"]
        # hairpin coords expanded to bounding box
        assert r["merged_hp_start0"] == "41234450"  # min of 34450, 34460
        assert r["merged_hp_end0"] == "41234580"    # max of 34580, 34570

        # Verify QC
        with (outdir / "qc_stage10_5.json").open() as f:
            qc = json.load(f)
        assert qc["groups_merged"] == 1
        assert qc["groups_singleton"] == 0
        assert qc["total_output_records"] == 1

def test_e2e_singleton_no_overlap():
    """No overlap = two singleton groups."""
    with tempfile.TemporaryDirectory() as tmp:
        outdir = Path(tmp) / "out"
        s1 = Path(tmp) / "s1.tsv"; s2 = Path(tmp) / "s2.tsv"

        make_peaks_known(s1, [
            {"peak_id":"p1","sample_id":"s1","chrom":"chr1","strand":"+",
             "peak_center0":"100","best_hp_start0":"50","best_hp_end0":"130",
             "best_rf_score":"0.82","known_status":"Known-Confirmed",
             "repeat_class":"None","depth_raw":"50","cpm":"12.3",
             "island_id":"isl1","anchor_type":"5p"},
        ])
        make_peaks_known(s2, [
            {"peak_id":"p2","sample_id":"s2","chrom":"chr1","strand":"+",
             "peak_center0":"500","best_hp_start0":"400","best_hp_end0":"500",
             "best_rf_score":"0.90","known_status":"Unknown",
             "repeat_class":"None","depth_raw":"30","cpm":"7.1",
             "island_id":"isl2","anchor_type":"3p"},
        ])

        rc = run_peaks_merge(Args([str(s1), str(s2)], str(outdir), 0.5))
        assert rc == 0

        with (outdir / "peaks.merged.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))

        assert len(rows) == 2
        assert all(r["merge_decision"] == "singleton" for r in rows)
        assert all(r["also_seen_in"] == "" for r in rows)
        assert all(r["n_samples"] == "1" for r in rows)

        with (outdir / "qc_stage10_5.json").open() as f:
            qc = json.load(f)
        assert qc["groups_merged"] == 0
        assert qc["groups_singleton"] == 2
        assert qc["total_output_records"] == 2

def test_e2e_requires_minimum_two_files():
    """run_peaks_merge raises ValueError with fewer than 2 inputs."""
    with tempfile.TemporaryDirectory() as tmp:
        outdir = Path(tmp) / "out"
        s1 = Path(tmp) / "s1.tsv"
        make_peaks_known(s1, [
            {"peak_id":"p1","sample_id":"s1","chrom":"chr1","strand":"+",
             "peak_center0":"100","best_hp_start0":"50","best_hp_end0":"130",
             "best_rf_score":"0.82","known_status":"Known-Confirmed",
             "repeat_class":"None","depth_raw":"50","cpm":"12.3",
             "island_id":"isl1","anchor_type":"5p"},
        ])
        try:
            run_peaks_merge(Args([str(s1)], str(outdir), 0.5))
            assert False, "Should have raised RuntimeError"
        except RuntimeError as e:
            assert "At least 2" in str(e)

def test_e2e_three_samples_best_score_primary():
    """Three overlapping: best-scoring sample is primary."""
    with tempfile.TemporaryDirectory() as tmp:
        outdir = Path(tmp) / "out"
        s1 = Path(tmp) / "s1.tsv"; s2 = Path(tmp) / "s2.tsv"; s3 = Path(tmp) / "s3.tsv"
        make_peaks_known(s1, [{"peak_id":"p1","sample_id":"A","chrom":"chr1","strand":"+",
             "peak_center0":"100","best_hp_start0":"50","best_hp_end0":"130",
             "best_rf_score":"0.75","known_status":"Known-Confirmed",
             "repeat_class":"None","depth_raw":"50","cpm":"12.3",
             "island_id":"isl1","anchor_type":"5p"}])
        make_peaks_known(s2, [{"peak_id":"p2","sample_id":"B","chrom":"chr1","strand":"+",
             "peak_center0":"105","best_hp_start0":"70","best_hp_end0":"135",
             "best_rf_score":"0.88","known_status":"Known-Atypical",
             "repeat_class":"None","depth_raw":"38","cpm":"9.8",
             "island_id":"isl2","anchor_type":"5p"}])
        make_peaks_known(s3, [{"peak_id":"p3","sample_id":"C","chrom":"chr1","strand":"+",
             "peak_center0":"110","best_hp_start0":"60","best_hp_end0":"140",
             "best_rf_score":"0.65","known_status":"Unknown",
             "repeat_class":"None","depth_raw":"20","cpm":"5.0",
             "island_id":"isl3","anchor_type":"3p"}])

        rc = run_peaks_merge(Args([str(s1), str(s2), str(s3)], str(outdir), 0.5))
        assert rc == 0

        with (outdir / "peaks.merged.tsv").open() as f:
            rows = list(csv.DictReader(f, delimiter="\t"))

        assert len(rows) == 1
        r = rows[0]
        assert r["peak_id"] == "p2", f"Expected primary=p2 (best score 0.88), got {r['peak_id']}"
        assert r["sample_id"] == "B"
        assert r["best_rf_score"] == "0.88"
        assert r["n_samples"] == "3"
        assert r["merge_decision"] == "merged"
        # also_seen_in has A and C
        assert "A:0.750000" in r["also_seen_in"]
        assert "C:0.650000" in r["also_seen_in"]
        # merged_from has all three
        assert "p1" in r["merged_from"] and "p2" in r["merged_from"] and "p3" in r["merged_from"]
        # merged coords cover full span
        assert r["merged_hp_start0"] == "50"
        assert r["merged_hp_end0"] == "140"
