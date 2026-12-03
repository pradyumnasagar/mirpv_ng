from __future__ import annotations
import tempfile, csv, json, sys
from pathlib import Path
import pysam

import pytest


def make_candidates_tsv(path, rows):
    cols = ["miRNA_name", "chrom", "mature_start0", "mature_end0", "mature_strand",
            "best_rf_score", "known_status"]
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def make_sorted_bam(path, chrom, length):
    header = {"HD": {"VN": "1.0", "SO": "coordinate"}, "SQ": [{"SN": chrom, "LN": length}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i, start in enumerate(range(95, 130, 5)):
            seg = pysam.AlignedSegment()
            seg.query_name = f"read{i}"
            seg.query_sequence = "ATCGATCGATCGATCGATCGAT"[0:22]
            seg.query_qualities = [30] * 22
            seg.flag = 0
            seg.reference_id = 0
            seg.reference_start = start
            seg.mapping_quality = 60
            seg.cigar = ((0, 22),)
            seg.template_length = 43
            out.write(seg)


class Args:
    def __init__(self, candidates_tsv, bam, genome, outdir, blocklist=None, sample_id=None):
        self.candidates_tsv = candidates_tsv
        self.bam = bam
        self.genome = genome
        self.outdir = outdir
        self.blocklist = blocklist
        self.sample_id = sample_id


def test_e2e_confirm_mature_full_flow(tmp_path):
    """Full flow: candidates TSV → confirm-mature → PNG + JSON + TSV."""
    outdir = tmp_path / "out"
    cand_tsv = tmp_path / "candidates.tsv"
    genome_fa = tmp_path / "genome.fa"
    bam_path = tmp_path / "sample.aln.bam"

    genome_fa.write_text(">chr1\n" + "N" * 10000 + "\n")

    make_candidates_tsv(cand_tsv, [
        {"miRNA_name": "hsa-let-7a-5p", "chrom": "chr1",
         "mature_start0": "95", "mature_end0": "117", "mature_strand": "+",
         "best_rf_score": "0.82", "known_status": "Known-Confirmed"},
    ])

    make_sorted_bam(bam_path, "chr1", 10000)
    pysam.index(str(bam_path))

    from mirpv_ng.confirm_mature import run_confirm_mature
    rc = run_confirm_mature(
        Args(str(cand_tsv), str(bam_path), str(genome_fa), str(outdir))
    )
    assert rc == 0

    summary = outdir / "confirmation_summary.tsv"
    assert summary.exists(), f"summary TSV not found. Files: {list(outdir.iterdir())}"

    with summary.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == 1
    r = rows[0]
    assert r["miRNA_name"] == "hsa-let-7a-5p"
    assert r["chrom"] == "chr1"
    assert r["mature_start"] == "95"
    assert r["mature_end"] == "117"
    assert r["category"] in ("CONFIRMED", "WEAK", "UNSUPPORTED")
    assert "depth_score" in r
    assert "entropy_score" in r
    assert "length_score" in r
    assert "read_count" in r
    assert int(r["read_count"]) > 0, "BAM has reads but read_count is 0"

    qc = outdir / "qc_stage13_5.json"
    assert qc.exists()
    with qc.open() as f:
        q = json.load(f)
    assert q["stage"] == "confirm-mature"
    assert q["total_candidates"] == 1
    assert q["confirmed"] + q["weak"] + q["unsupported"] == 1

    # PNG should exist (if matplotlib available)
    png_dir = outdir / "sample"
    if (png_dir / "hsa-let-7a-5p_chr1_95_117.png").exists():
        assert len(list(png_dir.glob("*.png"))) == 1


def test_e2e_confirm_mature_unsupported_no_reads(tmp_path):
    """Candidate with no overlapping BAM reads → UNSUPPORTED."""
    outdir = tmp_path / "out"
    cand_tsv = tmp_path / "candidates.tsv"
    genome_fa = tmp_path / "genome.fa"
    bam_path = tmp_path / "sample.aln.bam"

    genome_fa.write_text(">chr2\n" + "N" * 10000 + "\n")

    make_candidates_tsv(cand_tsv, [
        {"miRNA_name": "hsa-mir-99b", "chrom": "chr2",
         "mature_start0": "5000", "mature_end0": "5022", "mature_strand": "+",
         "best_rf_score": "0.71", "known_status": "Known-Confirmed"},
    ])

    # BAM has chr1 reads only — chr2 region has no reads
    header = {"HD": {"VN": "1.0", "SO": "coordinate"}, "SQ": [{"SN": "chr2", "LN": 10000}]}
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as out:
        seg = pysam.AlignedSegment()
        seg.query_name = "chr2_read"
        seg.query_sequence = "A" * 22
        seg.query_qualities = [30] * 22
        seg.flag = 0
        seg.reference_id = 0
        seg.reference_start = 9000  # far from mature region
        seg.mapping_quality = 60
        seg.cigar = ((0, 22),)
        out.write(seg)
    pysam.index(str(bam_path))

    from mirpv_ng.confirm_mature import run_confirm_mature
    rc = run_confirm_mature(
        Args(str(cand_tsv), str(bam_path), str(genome_fa), str(outdir))
    )
    assert rc == 0

    with (outdir / "confirmation_summary.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == 1
    assert rows[0]["category"] == "UNSUPPORTED"
    assert rows[0]["read_count"] == "0"


def test_e2e_confirm_mature_cli(tmp_path):
    """Confirm-mature CLI subprocess invocation."""
    outdir = tmp_path / "out"
    cand_tsv = tmp_path / "candidates.tsv"
    genome_fa = tmp_path / "genome.fa"
    bam_path = tmp_path / "sample.aln.bam"

    genome_fa.write_text(">chr1\n" + "N" * 10000 + "\n")

    make_candidates_tsv(cand_tsv, [
        {"miRNA_name": "hsa-let-7a-5p", "chrom": "chr1",
         "mature_start0": "95", "mature_end0": "117", "mature_strand": "+",
         "best_rf_score": "0.82", "known_status": "Known-Confirmed"},
    ])

    make_sorted_bam(bam_path, "chr1", 10000)
    pysam.index(str(bam_path))

    import subprocess
    result = subprocess.run(
        [sys.executable, "-m", "mirpv_ng.cli", "confirm-mature",
         "--candidates-tsv", str(cand_tsv),
         "--bam", str(bam_path),
         "--genome", str(genome_fa),
         "--outdir", str(outdir),
         "--sample-id", "test_sample"],
        capture_output=True, text=True
    )
    assert result.returncode == 0, f"CLI failed:\nSTDOUT: {result.stdout}\nSTDERR: {result.stderr}"
    assert (outdir / "confirmation_summary.tsv").exists()
    assert (outdir / "qc_stage13_5.json").exists()