"""
miRPV-NG v1.1 web interface: sequence-only mode.

Scores pre-miRNA candidates in FASTA input with the miRPV-NG v1.1 random forest
(same model and feature code as the command-line `score-fasta`), and optionally
predicts the mature miRNA position with the bundled XGBRanker.

Limits: FASTA input only (.fa/.fasta/.fas/.fna or pasted text), 5 MB per request,
2,000 sequences, 5,000 nt per sequence.
"""
from __future__ import annotations

import csv
import io
import json
import threading
import time
import uuid
from pathlib import Path

from flask import Flask, abort, jsonify, render_template, request, send_file

BASE_DIR = Path(__file__).resolve().parent
MODELS_DIR = BASE_DIR / "models"
RESULTS_DIR = BASE_DIR / "results"
RESULTS_DIR.mkdir(exist_ok=True)
PREMIRNA_MODEL = MODELS_DIR / "hsa_premirna_rf_v1.1_sigmoid.pkl"       # miRPV-NG classifier v1.1
MATURE_MODEL = MODELS_DIR / "hsa_mature_xgbrank_len18_26_v4.pkl"      # mature-position ranker v4
MODEL_VERSION = "v1.1"
EXAMPLES = json.loads((BASE_DIR / "examples.json").read_text())

MAX_UPLOAD_BYTES = 5 * 1024 * 1024
MAX_SEQS = 2000
MAX_SEQ_LEN = 5000
ALLOWED_EXT = (".fa", ".fasta", ".fas", ".fna")
HIGH_CUTOFF = 0.65      # pipeline Novel-High cutoff
POSSIBLE_CUTOFF = 0.274  # model decision threshold (max F1 on the calibration split); CLI pred_label


def label(score: float) -> str:
    if score >= HIGH_CUTOFF:
        return "High-confidence pre-miRNA"
    if score >= POSSIBLE_CUTOFF:
        return "Possible pre-miRNA"
    return "Unlikely to be a pre-miRNA"
VALID = set("ACGUN")

app = Flask(__name__)
app.config["MAX_CONTENT_LENGTH"] = MAX_UPLOAD_BYTES + 64 * 1024   # file plus form fields

jobs: dict = {}
_lock = threading.Lock()
_clf = None
_ranker = None


def _models():
    global _clf, _ranker
    with _lock:
        if _clf is None:
            from mirpv_ng.classifier import HairpinClassifier
            _clf = HairpinClassifier(model_path=str(PREMIRNA_MODEL), species="hsa", feature_set="extended",
                                     max_hairpin_len=220, max_seq_only_len=MAX_SEQ_LEN, window_len=100, step=20,
                                     tier1_min_pairs=18, tier1_min_mfe=-15.0, tier2_enabled=True)
        if _ranker is None and MATURE_MODEL.exists():
            from mirpv_ng.mature_model import MatureRanker
            _ranker = MatureRanker.load(str(MATURE_MODEL))
    return _clf, _ranker


class InputError(ValueError):
    pass


def parse_fasta(text: str):
    """Strict FASTA parser: header lines start with '>', sequences contain only A/C/G/U/T/N."""
    text = text.strip()
    if not text:
        raise InputError("No sequences provided.")
    if not text.startswith(">"):
        raise InputError("Input is not FASTA: the first line must start with '>'.")
    records, sid, buf = [], None, []
    for ln in text.splitlines():
        ln = ln.strip()
        if not ln:
            continue
        if ln.startswith(">"):
            if sid is not None:
                records.append((sid, "".join(buf)))
            sid, buf = (ln[1:].strip() or f"seq_{len(records) + 1}")[:100], []
        else:
            s = ln.upper().replace("T", "U")
            bad = set(s) - VALID
            if bad:
                raise InputError(f"Sequence '{sid}' contains characters that are not nucleotides: {''.join(sorted(bad))[:10]}")
            buf.append(s)
    if sid is not None:
        records.append((sid, "".join(buf)))
    records = [(i, s) for i, s in records if s]
    if not records:
        raise InputError("No sequences found in the FASTA input.")
    if len(records) > MAX_SEQS:
        raise InputError(f"Too many sequences ({len(records)}); the limit is {MAX_SEQS}.")
    long = [i for i, s in records if len(s) > MAX_SEQ_LEN]
    if long:
        raise InputError(f"Sequence '{long[0]}' is longer than {MAX_SEQ_LEN} nt.")
    return records


FIELDS = ["input_id", "length", "rf_score", "call", "hairpin_start", "hairpin_end", "hairpin_len", "mfe",
          "dotbracket", "hairpin_seq", "mature_arm", "mature_start", "mature_end", "mature_seq", "mature_score"]


def _run(job_id: str, records, want_mature: bool):
    job = jobs[job_id]
    try:
        job["status"] = "running"
        clf, ranker = _models()
        rows = []
        for n, (sid, seq) in enumerate(records, 1):
            job["progress"] = f"Scoring {n} of {len(records)}"
            out = clf.score_sequence_record(f"seq_{n}", seq)
            row = {"input_id": sid, "length": len(seq)}
            if out:
                best = max(out, key=lambda r: (float(r.get("rf_score", 0) or 0), int(r.get("length", 0))))
                s, e = int(best["start"]), int(best["end"])
                score = float(best["rf_score"])
                row.update(rf_score=round(score, 4), call=label(score),
                           hairpin_start=s + 1, hairpin_end=e, hairpin_len=e - s, mfe=best.get("mfe", ""),
                           dotbracket=best.get("dotbracket", ""), hairpin_seq=seq[s:e])
                if want_mature and ranker is not None and score >= POSSIBLE_CUTOFF and e - s >= 40:
                    pred = ranker.predict_top1(seq[s:e], lengths=(18, 19, 20, 21, 22, 23, 24), max_per_arm=40,
                                               min_paired_context=4, loop_buffer=0, fallback_loop_buffer=10,
                                               fallback_max_per_arm=160, fallback_min_paired_context=0)
                    if pred:
                        row.update(mature_arm=pred["arm"], mature_start=int(pred["start"]) + 1,
                                   mature_end=int(pred["end"]), mature_seq=pred["mature_seq"],
                                   mature_score=round(float(pred["score"]), 4))
            else:
                row.update(rf_score="", call="No hairpin found")
            rows.append(row)
        path = RESULTS_DIR / f"{job_id}.tsv"
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=FIELDS, delimiter="\t", extrasaction="ignore")
            w.writeheader(); w.writerows(rows)
        job.update(status="done", progress="Done", rows=rows, tsv=str(path))
    except Exception as exc:                       # report, do not crash the worker
        job.update(status="error", error=f"Scoring failed: {exc}")


@app.route("/")
def index():
    return render_template("index.html", examples=EXAMPLES, high=HIGH_CUTOFF, possible=POSSIBLE_CUTOFF, version=MODEL_VERSION,
                           max_mb=MAX_UPLOAD_BYTES // (1024 * 1024), max_seqs=MAX_SEQS, max_len=MAX_SEQ_LEN)


@app.route("/api/health")
def health():
    return jsonify(ok=True, model=PREMIRNA_MODEL.name, version=MODEL_VERSION, mature_model=MATURE_MODEL.name)


@app.route("/api/score", methods=["POST"])
def api_score():
    text = (request.form.get("input_text") or "").strip()
    up = request.files.get("fasta_file")
    if up and up.filename:
        if not up.filename.lower().endswith(ALLOWED_EXT):
            return jsonify(ok=False, error="Only FASTA files (.fa, .fasta, .fas, .fna) are accepted."), 400
        raw = up.read(MAX_UPLOAD_BYTES + 1)
        if len(raw) > MAX_UPLOAD_BYTES:
            return jsonify(ok=False, error=f"File is larger than {MAX_UPLOAD_BYTES // (1024 * 1024)} MB."), 413
        try:
            text = raw.decode("utf-8")
        except UnicodeDecodeError:
            return jsonify(ok=False, error="File is not a plain-text FASTA file."), 400
    if len(text.encode()) > MAX_UPLOAD_BYTES:
        return jsonify(ok=False, error=f"Input is larger than {MAX_UPLOAD_BYTES // (1024 * 1024)} MB."), 413
    try:
        records = parse_fasta(text)
    except InputError as e:
        return jsonify(ok=False, error=str(e)), 400
    job_id = uuid.uuid4().hex
    jobs[job_id] = {"status": "queued", "progress": "Queued", "created": time.time(), "n": len(records)}
    threading.Thread(target=_run, args=(job_id, records, request.form.get("predict_mature") == "true"), daemon=True).start()
    return jsonify(ok=True, job_id=job_id, n=len(records))


@app.route("/api/job/<job_id>")
def api_job(job_id):
    job = jobs.get(job_id)
    if not job:
        return jsonify(ok=False, error="Job not found (results are kept for 24 h)."), 404
    return jsonify(ok=True, status=job["status"], progress=job.get("progress"), error=job.get("error"),
                   rows=job.get("rows") if job["status"] == "done" else None)


@app.route("/api/result/<job_id>.tsv")
def api_result(job_id):
    job = jobs.get(job_id)
    if not job or job.get("status") != "done":
        abort(404)
    return send_file(job["tsv"], mimetype="text/tab-separated-values", as_attachment=True,
                     download_name=f"mirpv-ng_{job_id[:8]}.tsv")


@app.errorhandler(413)
def too_large(_e):
    return jsonify(ok=False, error=f"Upload is larger than {MAX_UPLOAD_BYTES // (1024 * 1024)} MB."), 413


def _cleanup():
    while True:
        time.sleep(3600)
        cutoff = time.time() - 24 * 3600
        for jid in [j for j, v in jobs.items() if v.get("created", 0) < cutoff]:
            tsv = jobs[jid].get("tsv")
            if tsv:
                Path(tsv).unlink(missing_ok=True)
            jobs.pop(jid, None)


threading.Thread(target=_cleanup, daemon=True).start()

if __name__ == "__main__":
    import os
    app.run(host="0.0.0.0", port=int(os.environ.get("PORT", 8080)))
