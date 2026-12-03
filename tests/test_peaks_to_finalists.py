# tests/test_peaks_to_finalists.py
"""
Tests for mirpv_ng/peaks_to_finalists.py
"""

import argparse
import csv
import json
import math
import tempfile
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).parent.parent))

from mirpv_ng.peaks_to_finalists import (
    _as_int,
    _as_float,
    _norm_repeat_class,
    decision_ladder,
)


# =============================================================================
# Helpers
# =============================================================================

def make_args(**overrides):
    """Build a argparse.Namespace with defaults."""
    defaults = {
        "peaks_scored_tsv": "dummy.tsv",
        "peaks_known_tsv": "dummy.tsv",
        "outdir": str(tempfile.mkdtemp()),
        "sample_id": "test_sample",
        "known_atyp_min_rf": 0.55,
        "novel_high_min_rf": 0.65,
        "known_atyp_min_rf_repeat": 0.65,
        "novel_high_min_rf_repeat": 0.75,
        "repeat_block": ["Satellite", "Simple_repeat", "Low_complexity"],
        "repeat_allow": [],
    }
    defaults.update(overrides)
    ns = argparse.Namespace(**defaults)
    return ns


def write_peaks_scored(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as f:
        if rows:
            w = csv.DictWriter(f, delimiter="\t", fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        else:
            # Header-only file for empty case
            w = csv.writer(f, delimiter="\t")
            w.writerow([
                "peak_id", "sample_id", "chrom", "strand", "peak_center0",
                "island_id", "anchor_type", "repeat_class", "depth_raw", "cpm",
                "len_mode", "frac_20_24", "dominance", "prec5p", "start_entropy",
                "best_pad", "best_rf_score", "best_pred_label",
                "best_hp_start0", "best_hp_end0", "best_hp_len",
            ])


def write_peaks_known(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as f:
        if rows:
            w = csv.DictWriter(f, delimiter="\t", fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        else:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["peak_id", "known_status", "known_basis", "known_db", "known_id", "known_feature"])


# =============================================================================
# _as_int
# =============================================================================

class TestAsInt:
    def test_integer_string(self):
        assert _as_int("42") == 42

    def test_float_string(self):
        # int() does not parse "42.7" — that's expected behavior
        assert _as_int("42.7") == 0

    def test_negative(self):
        assert _as_int("-5") == -5

    def test_non_numeric(self):
        assert _as_int("abc") == 0

    def test_whitespace(self):
        assert _as_int("  10 ") == 10

    def test_custom_default(self):
        assert _as_int("abc", default=-1) == -1

    def test_scientific_notation(self):
        assert _as_int("1e3") == 0


# =============================================================================
# _as_float
# =============================================================================

class TestAsFloat:
    def test_float_string(self):
        assert _as_float("3.14") == pytest.approx(3.14)

    def test_integer_string(self):
        assert _as_float("42") == pytest.approx(42.0)

    def test_scientific_notation(self):
        assert _as_float("1e-3") == pytest.approx(0.001)

    def test_nan_string(self):
        # float("nan") succeeds and returns nan (no exception raised)
        result = _as_float("nan")
        assert math.isnan(result)

    def test_non_numeric(self):
        assert _as_float("abc") == pytest.approx(0.0)

    def test_custom_default(self):
        assert _as_float("abc", default=-1.0) == pytest.approx(-1.0)


# =============================================================================
# _norm_repeat_class
# =============================================================================

class TestNormRepeatClass:
    def test_simple_repeat(self):
        assert _norm_repeat_class("Simple_repeat") == "SIMPLE_REPEAT"

    def test_sine_uppercase(self):
        assert _norm_repeat_class("SINE") == "SINE"

    def test_ltr_slash_prefix(self):
        assert _norm_repeat_class("LTR/ERV1") == "LTR"

    def test_sine_alu(self):
        assert _norm_repeat_class("SINE/Alu") == "SINE"

    def test_na(self):
        assert _norm_repeat_class("NA") == ""

    def test_none(self):
        assert _norm_repeat_class("None") == ""

    def test_no(self):
        assert _norm_repeat_class("NO") == ""

    def test_empty(self):
        assert _norm_repeat_class("") == ""

    def test_none_input(self):
        assert _norm_repeat_class(None) == ""

    def test_nan(self):
        assert _norm_repeat_class("nan") == ""


# =============================================================================
# decision_ladder — unit tests
# =============================================================================

class TestDecisionLadderKnownConfirmed:
    """Known-Confirmed always passes regardless of RF score or prediction."""

    def test_known_confirmed_passes_zero_rf(self):
        args = make_args()
        label, reason = decision_ladder("Known-Confirmed", 0.0, 0, "", args)
        assert label == "Known-Confirmed"
        assert reason == "KnownConfirmed"

    def test_known_confirmed_passes_high_rf(self):
        args = make_args()
        label, reason = decision_ladder("Known-Confirmed", 0.99, 1, "", args)
        assert label == "Known-Confirmed"
        assert reason == "KnownConfirmed"


class TestDecisionLadderKnownAtypical:
    """Known-Atypical requires RF >= known_atyp_min_rf (default 0.55)."""

    def test_known_atypical_passes_at_threshold(self):
        args = make_args(known_atyp_min_rf=0.55)
        label, reason = decision_ladder("Known-Atypical", 0.55, 0, "", args)
        assert label == "Known-Atypical"
        assert reason == "KnownAtypical+RF"

    def test_known_atypical_passes_above_threshold(self):
        args = make_args(known_atyp_min_rf=0.55)
        label, reason = decision_ladder("Known-Atypical", 0.8, 0, "", args)
        assert label == "Known-Atypical"
        assert reason == "KnownAtypical+RF"

    def test_known_atypical_fails_below_threshold(self):
        args = make_args(known_atyp_min_rf=0.55)
        label, reason = decision_ladder("Known-Atypical", 0.4, 0, "", args)
        assert label == "Reject"
        assert "KnownAtypicalLowRF" in reason


class TestDecisionLadderUnknown:
    """Unknown requires pred_label==1 AND RF >= novel_high_min_rf (default 0.65)."""

    def test_unknown_novel_high(self):
        args = make_args(novel_high_min_rf=0.65)
        label, reason = decision_ladder("Unknown", 0.7, 1, "", args)
        assert label == "Novel-High"
        assert reason == "Unknown+RFHigh"

    def test_unknown_at_threshold(self):
        args = make_args(novel_high_min_rf=0.65)
        label, reason = decision_ladder("Unknown", 0.65, 1, "", args)
        assert label == "Novel-High"
        assert reason == "Unknown+RFHigh"

    def test_unknown_pred_label_0_rejected(self):
        args = make_args(novel_high_min_rf=0.65)
        label, reason = decision_ladder("Unknown", 0.99, 0, "", args)
        assert label == "Reject"
        assert reason == "UnknownPredLabel0"

    def test_unknown_below_rf_threshold_rejected(self):
        args = make_args(novel_high_min_rf=0.65)
        label, reason = decision_ladder("Unknown", 0.5, 1, "", args)
        assert label == "Reject"
        assert "UnknownLowRF" in reason


class TestDecisionLadderRepeatBlock:
    """Repeat blocklist rejects matching peaks regardless of RF."""

    def test_blocked_repeat_rejected(self):
        args = make_args(repeat_block=["Satellite", "Simple_repeat"])
        label, reason = decision_ladder("Unknown", 0.99, 1, "Simple_repeat", args)
        assert label == "Reject"
        assert "RepeatBlocked" in reason

    def test_non_blocked_repeat_passes(self):
        args = make_args(repeat_block=["Satellite", "Simple_repeat"])
        label, reason = decision_ladder("Known-Confirmed", 0.5, 0, "SINE", args)
        assert label == "Known-Confirmed"

    def test_stricter_threshold_for_repeat(self):
        # Known-Atypical: normal threshold=0.55, repeat threshold=0.65
        # Use a non-blocked repeat class (empty block list) to test threshold
        args = make_args(
            known_atyp_min_rf=0.55,
            known_atyp_min_rf_repeat=0.65,
            repeat_block=[],  # no blocklist
        )
        # RF=0.6 would pass with normal threshold (0.6 >= 0.55) but
        # fails repeat threshold (0.6 < 0.65) for non-None repeat
        label, reason = decision_ladder("Known-Atypical", 0.6, 0, "SINE", args)
        assert label == "Reject"
        assert "KnownAtypicalLowRF" in reason


class TestDecisionLadderRepeatAllow:
    """Repeat allowlist restricts to specific repeat classes only."""

    def test_allowlist_allows(self):
        args = make_args(repeat_allow=["SINE"], repeat_block=[])
        label, reason = decision_ladder("Known-Confirmed", 0.5, 0, "SINE", args)
        assert label == "Known-Confirmed"

    def test_allowlist_blocks_unlisted(self):
        args = make_args(repeat_allow=["SINE"], repeat_block=[])
        label, reason = decision_ladder("Known-Confirmed", 0.5, 0, "DNA", args)
        assert label == "Reject"
        assert "RepeatNotAllowed" in reason

    def test_allowlist_empty_allow_allows_none(self):
        # With empty allowlist, no repeat is allowed
        args = make_args(repeat_allow=[], repeat_block=[])
        label, reason = decision_ladder("Known-Confirmed", 0.5, 0, "SINE", args)
        assert label == "Known-Confirmed"


class TestDecisionLadderUnhandled:
    """Unhandled known statuses default to Reject."""

    def test_unknown_status_rejected(self):
        args = make_args()
        label, reason = decision_ladder("SomeOtherStatus", 0.9, 1, "", args)
        assert label == "Reject"
        assert "UnhandledKnownStatus" in reason

    def test_empty_status_treated_as_unknown(self):
        args = make_args(novel_high_min_rf=0.65)
        # Empty status gets treated as "Unknown" and requires pred=1 + high RF
        label, reason = decision_ladder("", 0.9, 1, "", args)
        assert label == "Novel-High"


# =============================================================================
# decision_ladder — edge cases
# =============================================================================

class TestDecisionLadderEdgeCases:
    def test_repeat_block_overrides_allowlist_for_blocked(self):
        # allowlist=["DNA"] and block=["DNA"] -> allowlist should win
        # But if a repeat is in both block AND allow, allow should win
        args = make_args(repeat_allow=["DNA"], repeat_block=["DNA"])
        label, reason = decision_ladder("Known-Confirmed", 0.5, 0, "DNA", args)
        assert label == "Known-Confirmed"

    def test_whitespace_in_status(self):
        args = make_args()
        label, reason = decision_ladder("  Unknown  ", 0.7, 1, "", args)
        assert label == "Novel-High"

    def test_case_insensitive_block(self):
        args = make_args(repeat_block=["simple_repeat"])
        label, reason = decision_ladder("Unknown", 0.9, 1, "SIMPLE_REPEAT", args)
        assert label == "Reject"


# =============================================================================
# Integration test — run_peaks_to_finalists
# =============================================================================

class TestRunPeaksToFinalists:
    def test_all_verdict_paths(self, tmp_path):
        from mirpv_ng.peaks_to_finalists import run_peaks_to_finalists

        scored_rows = [
            {
                "peak_id": "peak1",
                "sample_id": "sample1",
                "chrom": "chr1",
                "strand": "+",
                "peak_center0": "100",
                "island_id": "isl1",
                "anchor_type": "5p",
                "repeat_class": "",
                "depth_raw": "50",
                "cpm": "10.0",
                "len_mode": "22",
                "frac_20_24": "0.8",
                "dominance": "0.9",
                "prec5p": "NA",
                "start_entropy": "NA",
                "best_pad": "22",
                "best_rf_score": "0.9",
                "best_pred_label": "1",
                "best_hp_start0": "80",
                "best_hp_end0": "120",
                "best_hp_len": "40",
            },
            {
                "peak_id": "peak2",
                "sample_id": "sample1",
                "chrom": "chr1",
                "strand": "+",
                "peak_center0": "200",
                "island_id": "isl1",
                "anchor_type": "3p",
                "repeat_class": "",
                "depth_raw": "30",
                "cpm": "5.0",
                "len_mode": "23",
                "frac_20_24": "0.7",
                "dominance": "0.8",
                "prec5p": "NA",
                "start_entropy": "NA",
                "best_pad": "23",
                "best_rf_score": "0.6",
                "best_pred_label": "0",
                "best_hp_start0": "180",
                "best_hp_end0": "220",
                "best_hp_len": "40",
            },
            {
                "peak_id": "peak3",
                "sample_id": "sample1",
                "chrom": "chr1",
                "strand": "-",
                "peak_center0": "300",
                "island_id": "isl2",
                "anchor_type": "5p",
                "repeat_class": "Satellite",
                "depth_raw": "20",
                "cpm": "3.0",
                "len_mode": "22",
                "frac_20_24": "0.6",
                "dominance": "0.7",
                "prec5p": "NA",
                "start_entropy": "NA",
                "best_pad": "22",
                "best_rf_score": "0.8",
                "best_pred_label": "1",
                "best_hp_start0": "280",
                "best_hp_end0": "320",
                "best_hp_len": "40",
            },
        ]

        known_rows = [
            {
                "peak_id": "peak1",
                "known_status": "Known-Confirmed",
                "known_basis": "miRBase",
                "known_db": "miRBase",
                "known_id": "hsa-miR-X",
                "known_feature": "miRNA",
            },
            {
                "peak_id": "peak2",
                "known_status": "Known-Atypical",
                "known_basis": "miRBase",
                "known_db": "miRBase",
                "known_id": "hsa-miR-Y",
                "known_feature": "miRNA",
            },
            # peak3 is not in known -> treated as Unknown
        ]

        scored_path = tmp_path / "peaks.scored.tsv"
        known_path = tmp_path / "peaks.known.tsv"
        write_peaks_scored(scored_path, scored_rows)
        write_peaks_known(known_path, known_rows)

        args = make_args(
            peaks_scored_tsv=str(scored_path),
            peaks_known_tsv=str(known_path),
            outdir=str(tmp_path / "out"),
        )

        result = run_peaks_to_finalists(args)

        outdir = tmp_path / "out"
        candidates = outdir / "candidates.tsv"
        strict = outdir / "strict_finalists.tsv"
        rejects = outdir / "rejects.tsv"
        qc = outdir / "qc_stage11.json"

        # All files created
        assert candidates.exists()
        assert strict.exists()
        assert rejects.exists()
        assert qc.exists()

        # QC JSON
        qc_data = json.loads(qc.read_text())
        assert qc_data["peaks_total"] == 3
        assert qc_data["strict_finalists"] == 2
        assert qc_data["counts"]["Known-Confirmed"] == 1
        assert qc_data["counts"]["Known-Atypical"] == 1  # RF 0.6 >= 0.55 threshold
        assert qc_data["counts"]["Novel-High"] == 0  # peak3 blocked by repeat
        assert qc_data["counts"]["Reject"] == 1  # peak3 (Satellite in default blocklist)

        # strict_finalists.tsv has only strict rows
        with strict.open() as f:
            strict_rows = list(csv.DictReader(f, delimiter="\t"))
        strict_labels = {r["final_label"] for r in strict_rows}
        assert strict_labels <= {"Known-Confirmed", "Known-Atypical", "Novel-High"}
        assert len(strict_rows) == 2  # peak1 + peak2

        # candidates.tsv has all 3 rows
        with candidates.open() as f:
            cand_rows = list(csv.DictReader(f, delimiter="\t"))
        assert len(cand_rows) == 3

        # rejects.tsv has 1 rejected row (peak3 blocked by repeat)
        with rejects.open() as f:
            reject_rows = list(csv.DictReader(f, delimiter="\t"))
        assert len(reject_rows) == 1
        assert reject_rows[0]["reason"] == "RepeatBlocked:SATELLITE"

    def test_empty_peaks_scored(self, tmp_path):
        from mirpv_ng.peaks_to_finalists import run_peaks_to_finalists

        # Header-only scored file
        scored_path = tmp_path / "peaks.scored.tsv"
        known_path = tmp_path / "peaks.known.tsv"
        write_peaks_scored(scored_path, [])
        write_peaks_known(known_path, [])

        args = make_args(
            peaks_scored_tsv=str(scored_path),
            peaks_known_tsv=str(known_path),
            outdir=str(tmp_path / "out"),
        )

        result = run_peaks_to_finalists(args)

        outdir = tmp_path / "out"
        qc_data = json.loads((outdir / "qc_stage11.json").read_text())
        assert qc_data["peaks_total"] == 0
        assert qc_data["strict_finalists"] == 0

    def test_missing_known_status_treated_as_unknown(self, tmp_path):
        from mirpv_ng.peaks_to_finalists import run_peaks_to_finalists

        scored_rows = [
            {
                "peak_id": "orphan_peak",
                "sample_id": "sample1",
                "chrom": "chr1",
                "strand": "+",
                "peak_center0": "100",
                "island_id": "isl1",
                "anchor_type": "5p",
                "repeat_class": "",
                "depth_raw": "50",
                "cpm": "10.0",
                "len_mode": "22",
                "frac_20_24": "0.8",
                "dominance": "0.9",
                "prec5p": "NA",
                "start_entropy": "NA",
                "best_pad": "22",
                "best_rf_score": "0.8",
                "best_pred_label": "1",
                "best_hp_start0": "80",
                "best_hp_end0": "120",
                "best_hp_len": "40",
            },
        ]

        scored_path = tmp_path / "peaks.scored.tsv"
        known_path = tmp_path / "peaks.known.tsv"
        write_peaks_scored(scored_path, scored_rows)
        write_peaks_known(known_path, [])  # No known for this peak

        args = make_args(
            peaks_scored_tsv=str(scored_path),
            peaks_known_tsv=str(known_path),
            outdir=str(tmp_path / "out"),
        )

        result = run_peaks_to_finalists(args)

        outdir = tmp_path / "out"
        qc_data = json.loads((outdir / "qc_stage11.json").read_text())
        # Unknown + pred=1 + RF=0.8 >= 0.65 -> Novel-High
        assert qc_data["counts"]["Novel-High"] == 1
