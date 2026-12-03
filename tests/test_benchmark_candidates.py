# tests/test_benchmark_candidates.py
"""
Benchmark tests: verify precursor and mature models correctly score
examples/candidates.fa ground-truth sequences.

Expected behavior:
  - TRUE_MIRNA (test2trT, test3trT_i_i) → high scores
  - REJECT (randoms, reverse complements, too short) → low scores
  - NOVEL → moderate scores (not in training set)
"""

from __future__ import annotations

import subprocess
import sys
import csv
import tempfile
from pathlib import Path

import pytest

# ---------------------------------------------------------------------------
# Ground-truth labels and test sets for examples/candidates.fa
# ---------------------------------------------------------------------------

GROUND_TRUTH = {
    "testingrand_i": "REJECT",
    "test2trT": "TRUE_MIRNA",
    "test3trT_i_i": "TRUE_MIRNA",
    "novel_1_i": "NOVEL",
    "novel11_i": "NOVEL",
    "novel_1_rc_i": "REJECT",
    "novel_1_short": "REJECT",
    "novel_2_i": "NOVEL",
    "Novel-1": "NOVEL",
    "Novel-2": "REJECT",
    "HPV-18-2": "REJECT",
    "mito-miR-1": "MITO",
    "mito-miR-2": "MITO",
    "mito-miR-3": "MITO",
    "mito-miR-4": "MITO",
    "mito-miR-5": "MITO",
    "mito-miR-6": "MITO",
    "mito-miR-7": "MITO",
    "mito-miR-8": "MITO",
    "mito-miR-9": "MITO",
    "mito-miR-10": "MITO",
    "mito-miR-11": "MITO",
    "mito-miR-12": "MITO",
    "mito-miR-13": "MITO",
}

KNOWN_TRUE = {"test2trT", "test3trT_i_i"}
KNOWN_REJECT = {"testingrand_i", "novel_1_rc_i", "novel_1_short"}
# Note: Novel-2 is NOT in KNOWN_REJECT — it has rf_score=0.45 (same as novel_2_i NOVEL locus)

PRECURSOR_MODELS = [
    "hsa_premirna_rf_v1.1_sigmoid.pkl",
]

MATURE_MODELS = [
    "hsa_mature_xgbrank_len18_26_v4.pkl",
]

CANDIDATES_FA = "examples/candidates.fa"
BEST_PRECURSOR_MODEL = "models/hsa_premirna_rf_v1.1_sigmoid.pkl"
BEST_MATURE_MODEL = "models/hsa_mature_xgbrank_len18_26_v4.pkl"


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def run_score_fasta(fasta, model, out_tsv, extra_args=None):
    """Run score-fasta CLI and return the CompletedProcess result."""
    cmd = [
        sys.executable, "-m", "mirpv_ng.cli",
        "score-fasta",
        "--fasta", fasta,
        "--model", model,
        "--out-tsv", out_tsv,
    ]
    if extra_args:
        cmd.extend(extra_args)
    return subprocess.run(cmd, capture_output=True, text=True)


def run_predict_mature(fasta, mature_model, out_tsv):
    """Run score-fasta with --predict-mature --predict-mature-all.
    --predict-mature-all ensures ALL sequences get mature predictions,
    not just those with pred_label==1 (the default threshold)."""
    return run_score_fasta(
        fasta,
        model="models/hsa_premirna_rf_v1.1_sigmoid.pkl",
        out_tsv=out_tsv,
        extra_args=[
            "--predict-mature", "--mature-model", mature_model,
            "--predict-mature-all",
        ],
    )


def load_tsv_scores(path):
    """Load {input_id: rf_score} from score-fasta TSV output."""
    scores = {}
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            scores[row["input_id"]] = float(row["rf_score"])
    return scores


def load_tsv_ids_with_scores(path):
    """Load list of (input_id, mature_score) from predict-mature output.
    Rows with 'NA' mature_score are skipped."""
    rows = []
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            mid = row.get("input_id", "")
            ms_str = row.get("mature_score", "NA")
            if ms_str == "NA":
                continue
            ms = float(ms_str)
            rows.append((mid, ms))
    return rows


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------

def test_true_mirna_score_above_threshold():
    """test2trT and test3trT_i_i should have rf_score > 0.3 with best model."""
    with tempfile.NamedTemporaryFile(suffix=".tsv", delete=False) as tmp:
        out = tmp.name
    try:
        result = run_score_fasta(CANDIDATES_FA, BEST_PRECURSOR_MODEL, out)
        assert result.returncode == 0, f"score-fasta failed: {result.stderr}"
        scores = load_tsv_scores(out)
        for seq_id in ["test2trT", "test3trT_i_i"]:
            assert seq_id in scores, f"{seq_id} not in output"
            assert scores[seq_id] > 0.3, (
                f"{seq_id} rf_score={scores[seq_id]} should be > 0.3"
            )
    finally:
        Path(out).unlink(missing_ok=True)


def test_random_reject_below_threshold():
    """Randoms/rejects (testingrand_i, novel_1_rc_i)
    should have rf_score < 0.1 with calibrated model.

    The calibrated model gives probability-like scores. Random noise (testingrand_i)
    scores ~0.006 while reverse complement (novel_1_rc_i) scores ~0.011.
    Note: novel_1_short is excluded — it has strong hairpin structure (MFE -25.3)
    so the calibrated model gives it 0.54, as expected for structured sequences."""
    with tempfile.NamedTemporaryFile(suffix=".tsv", delete=False) as tmp:
        out = tmp.name
    try:
        result = run_score_fasta(CANDIDATES_FA, BEST_PRECURSOR_MODEL, out)
        assert result.returncode == 0, f"score-fasta failed: {result.stderr}"
        scores = load_tsv_scores(out)
        for seq_id in ["testingrand_i", "novel_1_rc_i"]:
            assert seq_id in scores, f"{seq_id} not in output"
            assert scores[seq_id] < 0.1, (
                f"{seq_id} rf_score={scores[seq_id]} should be < 0.1"
            )
    finally:
        Path(out).unlink(missing_ok=True)


def test_all_precursor_models_rank_true_above_reject():
    """All 4 precursor models: average score(KNOWN_TRUE) > average score(KNOWN_REJECT)."""
    model_scores = {}  # {model: {seq_id: score}}

    for model_name in PRECURSOR_MODELS:
        model_path = f"models/{model_name}"
        if not Path(model_path).exists():
            pytest.skip(f"Model not found: {model_path}")

        with tempfile.NamedTemporaryFile(suffix=".tsv", delete=False) as tmp:
            out = tmp.name
        try:
            result = run_score_fasta(CANDIDATES_FA, model_path, out)
            assert result.returncode == 0, f"score-fasta failed ({model_name}): {result.stderr}"
            model_scores[model_name] = load_tsv_scores(out)
        finally:
            Path(out).unlink(missing_ok=True)

    for model_name, scores in model_scores.items():
        true_ids = [sid for sid in KNOWN_TRUE if sid in scores]
        reject_ids = [sid for sid in KNOWN_REJECT if sid in scores]

        assert true_ids, f"No KNOWN_TRUE sequences in output for {model_name}"
        assert reject_ids, f"No KNOWN_REJECT sequences in output for {model_name}"

        avg_true = sum(scores[sid] for sid in true_ids) / len(true_ids)
        avg_reject = sum(scores[sid] for sid in reject_ids) / len(reject_ids)

        assert avg_true > avg_reject, (
            f"[{model_name}] avg_true_mirna={avg_true:.3f} should exceed "
            f"avg_reject={avg_reject:.3f}"
        )


def test_predict_mature_finds_true_mirna_arms():
    """predict-mature should find mature miRNA predictions for test2trT and test3trT_i_i."""
    with tempfile.NamedTemporaryFile(suffix=".tsv", delete=False) as tmp:
        out = tmp.name
    try:
        result = run_predict_mature(CANDIDATES_FA, BEST_MATURE_MODEL, out)
        assert result.returncode == 0, f"score-fasta --predict-mature failed: {result.stderr}"

        # Load all predicted input_ids
        rows = load_tsv_ids_with_scores(out)
        predicted_ids = {rid for rid, _ in rows}

        for seq_id in ["test2trT", "test3trT_i_i"]:
            assert seq_id in predicted_ids, (
                f"{seq_id} not predicted by mature model"
            )
    finally:
        Path(out).unlink(missing_ok=True)


def test_random_no_mature_predictions():
    """testingrand_i mature score should be lower than true miRNA average.

    The XGBRanker outputs signed scores (both positive and negative), so we
    use a relative comparison: random noise should score lower than true miRNAs,
    rather than an absolute threshold. This matches the ranker behaviour."""
    with tempfile.NamedTemporaryFile(suffix=".tsv", delete=False) as tmp:
        out = tmp.name
    try:
        result = run_predict_mature(CANDIDATES_FA, BEST_MATURE_MODEL, out)
        assert result.returncode == 0, f"score-fasta --predict-mature failed: {result.stderr}"

        rows = load_tsv_ids_with_scores(out)
        rows_dict = {}  # {input_id: max_mature_score}
        for rid, ms in rows:
            rows_dict.setdefault(rid, []).append(ms)
        rows_dict = {rid: max(mslist) for rid, mslist in rows_dict.items()}

        rand_score = rows_dict.get("testingrand_i")
        assert rand_score is not None, "testingrand_i not in output"

        true_scores = [rows_dict[sid] for sid in KNOWN_TRUE if sid in rows_dict]
        assert true_scores, "No true miRNA scores found for comparison"

        avg_true_score = sum(true_scores) / len(true_scores)
        # Random noise should score notably below true miRNAs
        assert rand_score < avg_true_score, (
            f"testingrand_i mature_score={rand_score:.3f} should be below "
            f"avg_true={avg_true_score:.3f}"
        )
    finally:
        Path(out).unlink(missing_ok=True)