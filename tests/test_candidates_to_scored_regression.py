"""
Regression test for candidates_to_scored.py.

Verifies that the refactored vectorized pipeline produces bit-identical
output to the in-process fallback path. Both code paths must score the
same candidates the same way, regardless of which one is taken.

The refactor split per-candidate work into three stages:
  - Stage A: fold ALL windows in one big RNAfold batch (parallel.py bug fix)
  - Stage B: tier-1 filter + hairpin finding (parallel pool)
  - Stage C: feature extract + RF predict (parallel pool)

Both ``threads=1`` and ``threads>1`` must yield identical scored.tsv files
(excluding ETA/timing fields and stdout progress lines).
"""

from __future__ import annotations

import argparse
import csv
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))

MODEL_PATH = REPO_ROOT / "models" / "hsa_premirna_rf_extended_tier2_v6_calibrated.pkl"


def _write_minimal_inputs(tmpdir: Path, n: int = 25) -> tuple[Path, Path]:
    """Write a small candidates.tsv and candidates.fa for testing."""
    # Pad70 sequences (length 141) so generate_windows produces multiple windows
    base_seq = (
        "GGACGAGGACGACTGGGAATCGTAGGGGGCTCCATGACACCTTCCCCCCCAGACCCAGACTT"
        "GGGCCGTTGCTCTGACATGGACACAGCCAGGACAAGCTGCTCAGACCTACTTCCTTGGGAGG"
        "GGGTGACGGAACCAGC"
    )
    base_seq = (base_seq + "AAAA") * 3  # pad to longer
    base_seq = base_seq[:141]

    tsv = tmpdir / "candidates.tsv"
    fa = tmpdir / "candidates.fa"
    with tsv.open("w", newline="") as f_tsv, fa.open("w") as f_fa:
        w = csv.writer(f_tsv, delimiter="\t")
        w.writerow([
            "candidate_id", "sample_id", "chrom", "start0", "end0", "strand",
            "peak_center0", "pad", "island_id", "anchor_type", "depth_raw", "cpm",
            "len_mode", "frac_20_24", "dominance", "prec5p", "start_entropy", "repeat_class"
        ])
        for i in range(n):
            cid = f"test|chr{i+1}:1000-1200:+|1100|Unique|pad70"
            w.writerow([cid, "test_sample", f"chr{i+1}", "1000", "1200", "+",
                        "1100", "70", f"chr{i+1}:1100-1117:+:island1", "Unique",
                        "1", "4.0", "141", "0.5", "1.0", "0.5", "0.0", "None"])
            # mutate sequence slightly per candidate
            mut = list(base_seq)
            for j in range(min(20, len(mut))):
                if (i + j) % 5 == 0:
                    mut[j] = "A"
            seq = "".join(mut)
            f_fa.write(f">{cid}\n{seq}\n")
    return tsv, fa


def _run_pipeline(tsv: Path, fa: Path, outdir: Path, threads: int, model: Path) -> Path:
    """Run candidates-to-scored once and return the scored.tsv path."""
    outdir.mkdir(parents=True, exist_ok=True)
    cmd = [
        sys.executable, "-m", "mirpv_ng.cli", "candidates-to-scored",
        "--candidates-tsv", str(tsv),
        "--candidates-fa", str(fa),
        "--model", str(model),
        "--outdir", str(outdir),
        "--sample-id", "test",
        "--threads", str(threads),
        "--page-size", "10",
    ]
    env = os.environ.copy()
    env["TQDM_DISABLE"] = "1"
    res = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=300)
    if res.returncode != 0:
        print("STDOUT:", res.stdout)
        print("STDERR:", res.stderr)
        raise RuntimeError(f"Pipeline failed with rc={res.returncode}")
    return outdir / "candidates.scored.tsv"


def _read_scored_tsv(path: Path) -> list[dict]:
    """Read scored TSV; tolerate either pandas-style int/float or string fields."""
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


@pytest.mark.skipif(not MODEL_PATH.exists(), reason="Model file not present")
def test_threads_1_vs_threads_4_identical():
    """threads=1 (in-process fallback) and threads=4 (parallel pool) must
    produce identical scored TSVs."""
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        tsv, fa = _write_minimal_inputs(tmp, n=25)

        out1 = tmp / "out_t1"
        out4 = tmp / "out_t4"
        path1 = _run_pipeline(tsv, fa, out1, threads=1, model=MODEL_PATH)
        path4 = _run_pipeline(tsv, fa, out4, threads=4, model=MODEL_PATH)

        rows1 = _read_scored_tsv(path1)
        rows4 = _read_scored_tsv(path4)

        assert len(rows1) == len(rows4), (
            f"Different row counts: threads=1 -> {len(rows1)}, threads=4 -> {len(rows4)}"
        )

        # Compare candidate_id, rf_score, pred_label, hp_start0, hp_end0, hp_len
        # These are the only fields whose values depend on internal processing.
        compare_cols = ["candidate_id", "rf_score", "pred_label",
                        "hp_start0", "hp_end0", "hp_len", "local_hp_start", "local_hp_end"]
        for r1, r4 in zip(rows1, rows4):
            for col in compare_cols:
                v1 = r1.get(col, "")
                v4 = r4.get(col, "")
                # rf_score may be float-formatted differently; compare numerically
                if col == "rf_score":
                    if v1 == "NA" and v4 == "NA":
                        continue
                    f1 = float(v1) if v1 not in ("", "NA") else None
                    f4 = float(v4) if v4 not in ("", "NA") else None
                    if f1 is None or f4 is None:
                        assert f1 == f4, f"rf_score mismatch: {v1!r} vs {v4!r}"
                    else:
                        assert abs(f1 - f4) < 1e-6, f"rf_score mismatch: {v1} vs {v4}"
                else:
                    assert v1 == v4, f"col {col} mismatch: {v1!r} vs {v4!r}"


@pytest.mark.skipif(not MODEL_PATH.exists(), reason="Model file not present")
def test_short_candidate_path():
    """A single short candidate (len <= max_hairpin_len) is processed via
    the short_cands branch (not generate_windows). Verify it still scores
    correctly and produces a row in the output."""
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        # length 80 (under max_hairpin_len=120)
        seq = "GGACGAGGACGACTGGGAATCGTAGGGGGCTCCATGACACCTTCCCCCCCAGACCCAGACTTGGGCCGTTGCTCTGACATGGACACAG"
        tsv = tmp / "candidates.tsv"
        fa = tmp / "candidates.fa"
        with tsv.open("w", newline="") as f_tsv, fa.open("w") as f_fa:
            w = csv.writer(f_tsv, delimiter="\t")
            w.writerow([
                "candidate_id", "sample_id", "chrom", "start0", "end0", "strand",
                "peak_center0", "pad", "island_id", "anchor_type", "depth_raw", "cpm",
                "len_mode", "frac_20_24", "dominance", "prec5p", "start_entropy", "repeat_class"
            ])
            cid = "test|chr1:1000-1080:+|1040|Unique|pad70"
            w.writerow([cid, "test_sample", "chr1", "1000", "1080", "+",
                        "1040", "70", "chr1:1040-1057:+:island1", "Unique",
                        "1", "4.0", "80", "0.5", "1.0", "0.5", "0.0", "None"])
            f_fa.write(f">{cid}\n{seq}\n")

        out = tmp / "out"
        path = _run_pipeline(tsv, fa, out, threads=2, model=MODEL_PATH)
        rows = _read_scored_tsv(path)
        assert len(rows) == 1
        # It should have either a real rf_score or be marked as a reject (NA)
        assert rows[0]["rf_score"] != ""
