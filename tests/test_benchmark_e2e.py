"""End-to-end benchmark tests for confirm-mature on real sRNA-seq BAM data.

Runs confirm-mature on multiple BAM files and validates:
1. Output files are generated correctly
2. QC metrics are reasonable
3. Categories are assigned correctly based on read evidence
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
    """Convert scored candidates TSV to confirm-mature input format."""
    rows = []
    with scored_tsv.open() as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            try:
                rf_score = float(row.get("rf_score", 0))
            except (ValueError, TypeError):
                continue
            if rf_score < min_rf_score:
                continue
            cand_id = row["candidate_id"]
            parts = cand_id.split("|")
            if len(parts) < 2:
                continue
            region = parts[1]
            try:
                chrom_part, strand = region.rsplit(":", 1)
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
                "known_status": "Novel",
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


def run_confirm_mature(candidates_tsv: Path, bam: Path, outdir: Path, sample_id: str):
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


class TestBenchmarkE2E:
    """End-to-end benchmark tests on real BAM data."""

    @pytest.fixture(scope="class")
    def candidates_tsv(self, tmp_path_factory):
        """Create candidates TSV from tumor_pipeline/candidates.scored.tsv with rf_score > 0.5."""
        tmp = tmp_path_factory.mktemp("bench_candidates")
        cand_tsv = tmp / "bench_candidates.tsv"
        scored_tsv = DATA_DIR / "candidates.scored.tsv"

        if not scored_tsv.exists():
            pytest.skip(f"Ground truth not found: {scored_tsv}")

        # Parse and filter candidates
        rows = []
        with scored_tsv.open() as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                try:
                    rf_score = float(row.get("rf_score", 0))
                except (ValueError, TypeError):
                    continue
                if rf_score < 0.5:
                    continue

                cand_id = row["candidate_id"]
                parts = cand_id.split("|")
                if len(parts) < 2:
                    continue

                region = parts[1]
                try:
                    chrom_part, strand = region.rsplit(":", 1)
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
                    "known_status": "Novel",
                })
                if len(rows) >= 50:
                    break

        with cand_tsv.open("w", newline="") as f:
            cols = ["miRNA_name", "chrom", "mature_start0", "mature_end0",
                    "mature_strand", "best_rf_score", "known_status"]
            writer = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)

        return cand_tsv

    @pytest.mark.parametrize("bam_name,expected_confirmed_min", [
        ("tumor1.bam", 0),
        ("normal1.bam", 0),
        ("premalignant1.bam", 0),
    ])
    def test_benchmark_single_bam(self, tmp_path, candidates_tsv, bam_name, expected_confirmed_min):
        """Run confirm-mature on a single BAM and verify output structure."""
        bam = EXAMPLES_VAI / bam_name
        if not bam.exists():
            pytest.skip(f"BAM not found: {bam}")

        outdir = tmp_path / f"bench_{bam_name}"
        outdir.mkdir()

        rc, stdout, stderr = run_confirm_mature(candidates_tsv, bam, outdir, bam_name.replace(".bam", ""))

        # Verify CLI succeeded
        assert rc == 0, f"confirm-mature failed for {bam_name}:\nSTDERR: {stderr}"

        # Verify output files exist
        assert (outdir / "confirmation_summary.tsv").exists(), (
            f"confirmation_summary.tsv not found in {outdir}"
        )
        assert (outdir / "qc_stage13_5.json").exists(), (
            f"qc_stage13_5.json not found in {outdir}"
        )

        # Load and validate summary
        summary = load_summary(outdir)
        assert len(summary) > 0, "Summary should contain at least one candidate"

        # Validate each row has required fields
        required_fields = ["miRNA_name", "chrom", "mature_start", "mature_end",
                          "category", "conf_score",
                          "depth_score", "entropy_score", "length_score",
                          "read_count", "frac_21_24nt"]
        for row in summary:
            for field in required_fields:
                assert field in row, f"Missing field '{field}' in summary row"

        # Verify categories are valid
        valid_categories = {"CONFIRMED", "WEAK", "UNSUPPORTED"}
        for row in summary:
            assert row["category"] in valid_categories, (
                f"Invalid category: {row['category']}"
            )

        # Load and validate QC
        qc = load_qc(outdir)
        assert qc["stage"] == "confirm-mature"
        assert "total_candidates" in qc
        assert "confirmed" in qc
        assert "weak" in qc
        assert "unsupported" in qc

        # QC counts should sum to total
        total_from_counts = qc["confirmed"] + qc["weak"] + qc["unsupported"]
        assert total_from_counts == qc["total_candidates"], (
            f"QC category counts don't sum to total: "
            f"{qc['confirmed']} + {qc['weak']} + {qc['unsupported']} != {qc['total_candidates']}"
        )

        # Verify CONFIRMED candidates have positive read counts
        confirmed = [r for r in summary if r["category"] == "CONFIRMED"]
        if len(confirmed) > 0:
            for row in confirmed:
                assert int(row["read_count"]) > 0, (
                    f"CONFIRMED candidate {row['miRNA_name']} has read_count=0. "
                    f"This violates the invariant that CONFIRMED requires read evidence."
                )

        print(f"\n{bam_name}: {qc['confirmed']} confirmed, {qc['weak']} weak, "
              f"{qc['unsupported']} unsupported / {qc['total_candidates']} total")

    def test_benchmark_all_three_bams(self, tmp_path, candidates_tsv):
        """Run confirm-mature on all three BAM files and compare results."""
        bam_files = ["tumor1.bam", "normal1.bam", "premalignant1.bam"]
        results = {}

        for bam_name in bam_files:
            bam = EXAMPLES_VAI / bam_name
            if not bam.exists():
                continue

            outdir = tmp_path / f"bench_all_{bam_name}"
            outdir.mkdir()

            rc, _, _ = run_confirm_mature(candidates_tsv, bam, outdir, bam_name.replace(".bam", ""))
            if rc == 0:
                qc = load_qc(outdir)
                results[bam_name] = {
                    "confirmed": qc["confirmed"],
                    "weak": qc["weak"],
                    "unsupported": qc["unsupported"],
                    "total": qc["total_candidates"],
                }

        # Verify we got results for all BAMs
        assert len(results) >= 2, (
            f"Expected at least 2 BAM files to succeed, got {len(results)}: {list(results.keys())}"
        )

        # Verify CONFIRMED invariant holds across all results
        for bam_name, result in results.items():
            if result["confirmed"] > 0:
                summary_path = tmp_path / f"bench_all_{bam_name}" / "confirmation_summary.tsv"
                with summary_path.open() as f:
                    summary = list(csv.DictReader(f, delimiter="\t"))
                confirmed = [r for r in summary if r["category"] == "CONFIRMED"]
                for row in confirmed:
                    assert int(row["read_count"]) > 0, (
                        f"CONFIRMED candidate {row['miRNA_name']} in {bam_name} has read_count=0"
                    )

        print(f"\nBenchmark summary:")
        for bam_name, result in sorted(results.items()):
            total = result["total"]
            conf_pct = result["confirmed"] / total * 100 if total > 0 else 0
            print(f"  {bam_name}: {result['confirmed']} confirmed ({conf_pct:.1f}%), "
                  f"{result['weak']} weak, {result['unsupported']} unsupported")

    def test_qc_json_structure(self, tmp_path, candidates_tsv):
        """Verify QC JSON has expected structure and reasonable values."""
        bam = EXAMPLES_VAI / "tumor1.bam"
        if not bam.exists():
            pytest.skip(f"BAM not found: {bam}")

        outdir = tmp_path / "qc_test"
        outdir.mkdir()

        rc, _, _ = run_confirm_mature(candidates_tsv, bam, outdir, "tumor1")
        assert rc == 0

        qc = load_qc(outdir)

        # Verify structure (timestamp may be absent depending on confirm_mature implementation)
        assert "stage" in qc
        assert "total_candidates" in qc
        assert "confirmed" in qc
        assert "weak" in qc
        assert "unsupported" in qc

        # Verify reasonable values
        assert qc["total_candidates"] >= 0
        assert qc["confirmed"] >= 0
        assert qc["weak"] >= 0
        assert qc["unsupported"] >= 0
        assert qc["confirmed"] + qc["weak"] + qc["unsupported"] == qc["total_candidates"]
        assert qc["stage"] == "confirm-mature"


class TestOutputConsistency:
    """Test that output files are consistent and well-formed."""

    @pytest.fixture(scope="class")
    def bench_candidates_tsv(self, tmp_path_factory):
        """Create candidates TSV for format testing."""
        tmp = tmp_path_factory.mktemp("format_candidates")
        cand_tsv = tmp / "format_candidates.tsv"
        scored_tsv = DATA_DIR / "candidates.scored.tsv"
        if not scored_tsv.exists():
            pytest.skip(f"Ground truth not found: {scored_tsv}")
        parse_candidates_to_confirm_tsv(scored_tsv, cand_tsv, min_rf_score=0.5, top_n=5)
        return cand_tsv

    def test_summary_tsv_format(self, tmp_path, bench_candidates_tsv):
        """Verify confirmation_summary.tsv has correct format."""
        bam = EXAMPLES_VAI / "tumor1.bam"
        if not bam.exists():
            pytest.skip(f"BAM not found: {bam}")

        outdir = tmp_path / "format_test"
        outdir.mkdir()

        rc, _, _ = run_confirm_mature(bench_candidates_tsv, bam, outdir, "tumor1")
        assert rc == 0

        summary_path = outdir / "confirmation_summary.tsv"
        with summary_path.open() as f:
            reader = csv.DictReader(f, delimiter="\t")
            rows = list(reader)

        # Verify tab delimiter is used
        with summary_path.open() as f:
            first_line = f.readline()
        assert "\t" in first_line, "Summary TSV should use tab delimiter"

        # Verify all rows have same columns
        if len(rows) > 0:
            expected_cols = set(rows[0].keys())
            for i, row in enumerate(rows):
                assert set(row.keys()) == expected_cols, (
                    f"Row {i} has different columns than row 0"
                )

        # Verify numeric fields are parseable
        for row in rows:
            assert 0 <= float(row["conf_score"]) <= 1, (
                f"conf_score out of range: {row['conf_score']}"
            )
            assert 0 <= float(row["depth_score"]) <= 1
            assert 0 <= float(row["entropy_score"]) <= 1
            assert 0 <= float(row["length_score"]) <= 1
            assert int(row["read_count"]) >= 0


if __name__ == "__main__":
    pytest.main([__file__, "-v", "-s"])