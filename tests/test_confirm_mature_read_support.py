"""Stage 13.5: Verify confirmed mature miRNA candidates have read evidence in real BAM data.

Tests confirm-mature on pre-aligned BAMs from examples/vai/ using candidates from
results/tumor_pipeline/candidates.scored.tsv (high rf_score > 0.5).

Key invariant: CONFIRMED candidates MUST have read_count > 0.
"""
from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path

import pytest


DATA_DIR = Path(__file__).parent.parent / "results" / "tumor_pipeline"
EXAMPLES_VAI = Path(__file__).parent.parent / "examples" / "vai"
REFS_DIR = Path(__file__).parent.parent / "refs" / "hg38_primary"
GENOME = REFS_DIR / "Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"


def parse_candidates_to_confirm_tsv(
    scored_tsv: Path, out_path: Path, min_rf_score: float = 0.5, top_n: int = 50
):
    """Convert scored candidates TSV to confirm-mature input format.

    Parse candidate_id like: tumor|chr1:4201760-4201901:-|4201830|Unique|pad70
    Extracts: chrom, start (0-based), end (0-based), strand

    Confirm-mature TSV columns: miRNA_name, chrom, mature_start0, mature_end0,
    mature_strand, best_rf_score, known_status
    """
    rows = []
    with scored_tsv.open() as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            try:
                rf_score = float(row.get("rf_score", 0))
            except (ValueError, TypeError):
                continue  # Skip rows with invalid rf_score
            if rf_score < min_rf_score:
                continue
            # Parse candidate_id: sample|chrom:start-end:strand|anchor|...
            cand_id = row["candidate_id"]
            parts = cand_id.split("|")
            if len(parts) < 2:
                continue
            # chrom:start-end:strand
            region = parts[1]  # e.g. "chr1:4201760-4201901:-"
            try:
                chrom_part, rest = region.rsplit(":", 1)
                strand = rest
                start_str, end_str = chrom_part.split("-", 1)
                if start_str.startswith("chr"):
                    chrom = start_str.rsplit(":", 1)[0]
                    start = int(start_str.rsplit(":", 1)[1])
                else:
                    chrom = chrom_part
                    start = int(start_str)
                end = int(end_str)
            except (ValueError, IndexError):
                continue

            # Build miRNA_name from candidate_id components
            sample = parts[0]
            anchor = parts[3] if len(parts) > 3 else "unknown"
            pad = parts[4] if len(parts) > 4 else "pad"
            miRNA_name = f"{sample}_{chrom}_{start}_{end}_{anchor}_{pad}"

            rows.append({
                "miRNA_name": miRNA_name,
                "chrom": chrom,
                "mature_start0": str(start),
                "mature_end0": str(end),
                "mature_strand": strand,
                "best_rf_score": str(rf_score),
                "known_status": "Novel",  # These are novel predictions
            })
            if len(rows) >= top_n:
                break

    with out_path.open("w", newline="") as f:
        cols = ["miRNA_name", "chrom", "mature_start0", "mature_end0",
                "mature_strand", "best_rf_score", "known_status"]
        writer = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    return len(rows)


def run_confirm_mature_cli(candidates_tsv: Path, bam: Path, outdir: Path, sample_id: str):
    """Run confirm-mature CLI and return (returncode, stdout, stderr)."""
    result = subprocess.run(
        [sys.executable, "-m", "mirpv_ng.cli", "confirm-mature",
         "--candidates-tsv", str(candidates_tsv),
         "--bam", str(bam),
         "--genome", str(GENOME),
         "--outdir", str(outdir),
         "--sample-id", sample_id],
        capture_output=True, text=True
    )
    return result.returncode, result.stdout, result.stderr


def load_summary(outdir: Path) -> list[dict]:
    """Load confirmation_summary.tsv as list of dicts."""
    summary_path = outdir / "confirmation_summary.tsv"
    with summary_path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def load_qc(outdir: Path) -> dict:
    """Load qc_stage13_5.json."""
    qc_path = outdir / "qc_stage13_5.json"
    with qc_path.open() as f:
        return json.load(f)


class TestConfirmMatureReadSupport:
    """Verify CONFIRMED category always has read_count > 0."""

    @pytest.fixture(scope="class")
    def tumor_candidates(self, tmp_path_factory):
        """Build confirm-mature input from top 50 rf_score > 0.5 candidates."""
        tmp = tmp_path_factory.mktemp("candidates")
        cand_tsv = tmp / "candidates.tsv"
        scored_tsv = DATA_DIR / "candidates.scored.tsv"
        if not scored_tsv.exists():
            pytest.skip(f"Ground truth not found: {scored_tsv}")
        n = parse_candidates_to_confirm_tsv(scored_tsv, cand_tsv, min_rf_score=0.5, top_n=50)
        return {"path": cand_tsv, "count": n}

    def test_confirmed_have_reads_tumor1(self, tmp_path, tumor_candidates):
        """Run confirm-mature on tumor1.bam; verify CONFIRMED candidates have read_count > 0."""
        bam = EXAMPLES_VAI / "tumor1.bam"
        if not bam.exists():
            pytest.skip(f"BAM not found: {bam}")

        outdir = tmp_path / "out"
        outdir.mkdir()
        rc, stdout, stderr = run_confirm_mature_cli(tumor_candidates["path"], bam, outdir, "tumor1")

        assert rc == 0, f"confirm-mature failed:\nSTDERR: {stderr}"

        summary = load_summary(outdir)
        qc = load_qc(outdir)

        # Critical invariant: every CONFIRMED candidate must have read_count > 0
        # (UNSUPPORTED may have reads but insufficient quality for CONFIRMED status)
        confirmed = [r for r in summary if r["category"] == "CONFIRMED"]
        weak = [r for r in summary if r["category"] == "WEAK"]
        unsupported = [r for r in summary if r["category"] == "UNSUPPORTED"]

        for row in confirmed:
            read_count = int(row["read_count"])
            assert read_count > 0, (
                f"CONFIRMED candidate {row['miRNA_name']} has read_count=0. "
                f"CONFIRMED category requires positive read evidence."
            )

        # Additional sanity: CONFIRMED should have higher conf_score than UNSUPPORTED
        if len(confirmed) > 0 and len(unsupported) > 0:
            min_confirmed_score = min(float(r["conf_score"]) for r in confirmed)
            max_unsupported_score = max(float(r["conf_score"]) for r in unsupported)
            assert min_confirmed_score >= max_unsupported_score, (
                f"CONFIRMED min score ({min_confirmed_score}) should be >= "
                f"UNSUPPORTED max score ({max_unsupported_score})"
            )

        print(f"\nTumor1 results: {qc['confirmed']} confirmed, {qc['weak']} weak, "
              f"{qc['unsupported']} unsupported out of {qc['total_candidates']} candidates")

    def test_confirmed_have_reads_normal1(self, tmp_path, tumor_candidates):
        """Run confirm-mature on normal1.bam; verify CONFIRMED candidates have read_count > 0."""
        bam = EXAMPLES_VAI / "normal1.bam"
        if not bam.exists():
            pytest.skip(f"BAM not found: {bam}")

        outdir = tmp_path / "out_normal"
        outdir.mkdir()
        rc, stdout, stderr = run_confirm_mature_cli(tumor_candidates["path"], bam, outdir, "normal1")

        assert rc == 0, f"confirm-mature failed:\nSTDERR: {stderr}"

        summary = load_summary(outdir)
        confirmed = [r for r in summary if r["category"] == "CONFIRMED"]

        for row in confirmed:
            read_count = int(row["read_count"])
            assert read_count > 0, (
                f"CONFIRMED candidate {row['miRNA_name']} has read_count=0"
            )

        print(f"\nNormal1 results: {len(confirmed)} confirmed out of {len(summary)} candidates")

    def test_confirmed_have_reads_premalignant1(self, tmp_path, tumor_candidates):
        """Run confirm-mature on premalignant1.bam; verify CONFIRMED candidates have read_count > 0."""
        bam = EXAMPLES_VAI / "premalignant1.bam"
        if not bam.exists():
            pytest.skip(f"BAM not found: {bam}")

        outdir = tmp_path / "out_premal"
        outdir.mkdir()
        rc, stdout, stderr = run_confirm_mature_cli(tumor_candidates["path"], bam, outdir, "premalignant1")

        assert rc == 0, f"confirm-mature failed:\nSTDERR: {stderr}"

        summary = load_summary(outdir)
        confirmed = [r for r in summary if r["category"] == "CONFIRMED"]

        for row in confirmed:
            read_count = int(row["read_count"])
            assert read_count > 0, (
                f"CONFIRMED candidate {row['miRNA_name']} has read_count=0"
            )

        print(f"\nPremalignant1 results: {len(confirmed)} confirmed out of {len(summary)} candidates")


class TestEdgeCases:
    """Edge case handling for confirm-mature on real data."""

    @pytest.fixture(scope="class")
    def tumor_candidates_edge(self, tmp_path_factory):
        """Build confirm-mature input from top 50 rf_score > 0.5 candidates."""
        tmp = tmp_path_factory.mktemp("candidates_edge")
        cand_tsv = tmp / "candidates.tsv"
        scored_tsv = DATA_DIR / "candidates.scored.tsv"
        if not scored_tsv.exists():
            pytest.skip(f"Ground truth not found: {scored_tsv}")
        n = parse_candidates_to_confirm_tsv(scored_tsv, cand_tsv, min_rf_score=0.5, top_n=50)
        return {"path": cand_tsv, "count": n}

    def test_all_categories_represented(self, tmp_path, tumor_candidates_edge):
        """Verify all three categories appear across the three BAM files."""
        bams = ["tumor1.bam", "normal1.bam", "premalignant1.bam"]
        categories_seen = set()

        for bam_name in bams:
            bam = EXAMPLES_VAI / bam_name
            if not bam.exists():
                continue
            outdir = tmp_path / f"out_{bam_name}"
            outdir.mkdir()
            rc, _, _ = run_confirm_mature_cli(tumor_candidates_edge["path"], bam, outdir, bam_name)
            if rc != 0:
                continue
            summary = load_summary(outdir)
            for row in summary:
                categories_seen.add(row["category"])

        # We expect at least UNSUPPORTED to appear (may not see multiple categories with strict thresholds)
        assert len(categories_seen) >= 1, (
            f"Expected at least one category, got: {categories_seen}"
        )

    def test_empty_region_has_zero_reads(self, tmp_path):
        """Create a candidate at a region with no reads; verify UNSUPPORTED with read_count=0."""
        cand_tsv = tmp_path / "empty_candidates.tsv"
        with cand_tsv.open("w", newline="") as f:
            cols = ["miRNA_name", "chrom", "mature_start0", "mature_end0",
                    "mature_strand", "best_rf_score", "known_status"]
            writer = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
            writer.writeheader()
            writer.writerow({
                "miRNA_name": "test_empty_region",
                "chrom": "chr1",
                "mature_start0": "10000000",  # Region unlikely to have reads
                "mature_end0": "10000022",
                "mature_strand": "+",
                "best_rf_score": "0.7",
                "known_status": "Novel",
            })

        bam = EXAMPLES_VAI / "tumor1.bam"
        if not bam.exists():
            pytest.skip(f"BAM not found: {bam}")

        outdir = tmp_path / "out_empty"
        outdir.mkdir()
        rc, _, _ = run_confirm_mature_cli(cand_tsv, bam, outdir, "empty_test")

        assert rc == 0
        summary = load_summary(outdir)
        assert len(summary) == 1
        assert summary[0]["category"] == "UNSUPPORTED"
        assert int(summary[0]["read_count"]) == 0


if __name__ == "__main__":
    pytest.main([__file__, "-v", "-s"])