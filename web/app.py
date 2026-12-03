"""
mirpv-web: Flask backend for miRPV-NG sequence-only web interface.
"""
from __future__ import annotations

import csv
import os
import re
import secrets
import threading
import time
import uuid
from pathlib import Path

from flask import (
    Flask, jsonify, render_template, request, send_file,
)

BASE_DIR = Path(__file__).resolve().parent
MIRPV_NG_DIR = BASE_DIR / "mirpv_ng"
MODELS_DIR = BASE_DIR / "models"
UPLOADS_DIR = BASE_DIR / "uploads"
RESULTS_DIR = BASE_DIR / "results"

UPLOADS_DIR.mkdir(exist_ok=True)
RESULTS_DIR.mkdir(exist_ok=True)

DEFAULT_PREMIRNA_MODEL = str(MODELS_DIR / "default_premirna_model.pkl")
DEFAULT_MATURE_MODEL = str(MODELS_DIR / "default_mature_model.pkl")

import sys
sys.path.insert(0, str(MIRPV_NG_DIR))

app = Flask(__name__)
app.secret_key = os.environ.get("FLASK_SECRET_KEY", secrets.token_hex(32))
app.config["MAX_CONTENT_LENGTH"] = 50 * 1024 * 1024

sessions: dict = {}
jobs: dict = {}
jobs_lock = threading.Lock()

def _cleanup():
    cutoff = time.time() - 6 * 3600
    with jobs_lock:
        dead = [jid for jid, j in jobs.items() if j.get("created", 0) < cutoff]
        for jid in dead:
            for k in ("tsv_path", "html_path"):
                p = jobs[jid].get(k)
                if p and Path(p).exists():
                    try: Path(p).unlink()
                    except OSError: pass
            del jobs[jid]
    cutoff_s = time.time() - 24 * 3600
    global sessions
    sessions = {k: v for k, v in sessions.items() if v.get("created", 0) > cutoff_s}

threading.Thread(target=lambda: [time.sleep(1800), _cleanup()], daemon=True).start()


def _run_full_pipeline_job(job_id: str, params: dict):
    """Chain: score-fasta -> validate-seqonly -> mature prediction, with best-candidate selection and genome re-extraction."""
    try:
        jobs[job_id]["status"] = "running"
        jobs[job_id]["progress"] = "Starting..."
        jobs[job_id]["done"] = 0
        print(f"[DEBUG {job_id}] Pipeline starting, loading models...", flush=True)
        from mirpv_ng.classifier import HairpinClassifier, load_rf_model
        print(f"[DEBUG {job_id}] classifier imported OK", flush=True)
        from mirpv_ng.features import read_fasta, run_rnafold
        from mirpv_ng.seqonly_validate import run_stage_a, run_stage_b, compute_verdict, parse_coords_from_header

        # Phase 1: Score
        jobs[job_id]["progress"] = "Phase 1/3: Scoring precursors..."
        jobs[job_id]["done"] = 1

        clf = HairpinClassifier(
            model_path=params.get("model_path", DEFAULT_PREMIRNA_MODEL),
            species=params.get("species", "hsa"),
            feature_set=params.get("feature_set", "extended"),
            max_hairpin_len=params.get("max_hairpin_len", 220),
            max_seq_only_len=params.get("max_seq_only_len", 5000),
            window_len=params.get("window_len", 100),
            step=params.get("step", 20),
            tier1_min_pairs=params.get("tier1_min_pairs", 18),
            tier1_min_mfe=params.get("tier1_min_mfe", -15.0),
            tier2_enabled=params.get("tier2"),
        )

        model_path = params.get("model_path", DEFAULT_PREMIRNA_MODEL)
        model_info = load_rf_model(model_path)

        mature_ranker = None
        if params.get("predict_mature"):
            mp = params.get("mature_model_path")
            if mp and Path(mp).exists():
                from mirpv_ng.mature_model import MatureRanker
                mature_ranker = MatureRanker.load(mp)
            elif Path(DEFAULT_MATURE_MODEL).exists():
                from mirpv_ng.mature_model import MatureRanker
                mature_ranker = MatureRanker.load(DEFAULT_MATURE_MODEL)

        fasta_path = params.get("fasta_path")
        input_text = params.get("input_text")
        records = []
        if fasta_path and Path(fasta_path).exists():
            records = read_fasta(fasta_path)
        elif input_text:
            lines_in = input_text.strip().splitlines()
            seq_buf, current_id = [], "seq_1"
            for line in lines_in:
                line = line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if seq_buf:
                        records.append((current_id, "".join(seq_buf)))
                    seq_buf = []
                    current_id = line[1:].strip() or f"seq_{len(records)+1}"
                else:
                    seq_buf.append(line.upper().replace("T", "U"))
            if seq_buf:
                records.append((current_id, "".join(seq_buf)))

        if not records:
            jobs[job_id]["status"] = "error"
            jobs[job_id]["error"] = "No valid sequences found in input."
            return

        total = len(records)
        jobs[job_id]["total"] = total
        scored_rows = []
        pass_records = []

        for i, (seq_id, seq) in enumerate(records):
            jobs[job_id]["progress"] = f"Scoring {seq_id} ({i+1}/{total})"
            jobs[job_id]["done"] = i + 1
            rows = clf.score_sequence_record(seq_id, seq)
            for r in rows:
                r["source_id"] = seq_id
                scored_rows.append(r)
                if r.get("pred_label") == "1":
                    pass_records.append((seq_id, seq, r))

        # Add hairpin_seq to each row for display
        for row in scored_rows:
            if not row.get("hairpin_seq"):
                s = int(row.get("start", 0))
                e = int(row.get("end", len(seq)))
                row["hairpin_seq"] = seq[s:e]

        # Best-candidate selection (mirrors CLI: filter by length, pick top by RF score then length)
        MIN_LEN = 60
        MAX_LEN = max(params.get("max_hairpin_len", 220), 220)

        def _rec_len(r):
            try: return int(r.get("length", int(r["end"]) - int(r["start"])))
            except: return 0
        def _rec_score(r):
            try: return float(r.get("rf_score", "nan"))
            except: return float("-inf")

        filtered = [r for r in scored_rows if MIN_LEN <= _rec_len(r) <= MAX_LEN]
        display_rows = filtered if filtered else scored_rows
        best = sorted(display_rows, key=lambda r: (_rec_score(r), _rec_len(r)), reverse=True)[0]
        best_rows = [best]

        jobs[job_id]["result_rows"] = scored_rows
        jobs[job_id]["best_rows"] = best_rows
        jobs[job_id]["validate_rows"] = []
        jobs[job_id]["mature_rows"] = []
        jobs[job_id]["tsv_path"] = _write_tsv(scored_rows, f"{job_id}_score_fasta.tsv")
        jobs[job_id]["html_path"] = _write_html_report(scored_rows, f"{job_id}_score_fasta.html")

        if not pass_records:
            jobs[job_id]["status"] = "done"
            jobs[job_id]["progress"] = "Done - no PASS precursors for further analysis"
            return

        # Phase 2: Validate (best candidate per input sequence)
        jobs[job_id]["progress"] = f"Phase 2/3: Validating {len(pass_records)} precursors..."
        jobs[job_id]["done"] = total + 1

        best_by_id = {}
        for (sid, full_seq, scored_r) in pass_records:
            if sid not in best_by_id or _rec_score(scored_r) > _rec_score(best_by_id[sid][2]):
                best_by_id[sid] = (sid, full_seq, scored_r)
        validate_targets = list(best_by_id.values())

        validate_rows = []
        mature_seqs = []
        genome_path = params.get("genome_path")
        genome_idx = None

        for i, (seq_id, full_seq, scored_r) in enumerate(validate_targets):
            jobs[job_id]["done"] = total + i + 1
            jobs[job_id]["progress"] = f"Validating {seq_id} ({i+1}/{len(validate_targets)})"
            if not full_seq or len(full_seq) < 40:
                continue
            try:
                struct, mfe = run_rnafold(full_seq)
                stageA = run_stage_a(full_seq, struct, mature_model=mature_ranker)
                stageB = run_stage_b(full_seq, struct, mfe, model_info, model_path, stageA,
                                     tier2_enabled=params.get("tier2", True))
                verdict, recommendation = compute_verdict(
                    stageB.precursor_score, stageA.mature_score,
                    stageB.threshold_q95, stageB.threshold_q99,
                    mature_min=params.get("mature_min", 0.6),
                )
                best_seq = full_seq
                best_stageA = stageA
                best_stageB = stageB
                best_verdict = verdict
                best_rec = recommendation

                # Genome re-extraction
                if genome_path and Path(genome_path).exists():
                    coords = parse_coords_from_header(seq_id)
                    if coords:
                        if genome_idx is None:
                            genome_idx = {r.id: str(r.seq).upper().replace("T", "U")
                                          for r in read_fasta(genome_path)}
                        chrom, start, end = coords
                        if chrom in genome_idx:
                            flank = params.get("genome_flank", 30)
                            reext_seq = genome_idx[chrom][max(0, start-flank):end+flank]
                            if len(reext_seq) >= 40:
                                reext_struct, reext_mfe = run_rnafold(reext_seq)
                                reext_stageA = run_stage_a(reext_seq, reext_struct, mature_model=mature_ranker)
                                reext_stageB = run_stage_b(reext_seq, reext_struct, reext_mfe, model_info, model_path, reext_stageA,
                                                             tier2_enabled=params.get("tier2", True))
                                if reext_stageB.precursor_score > best_stageB.precursor_score:
                                    best_seq = reext_seq
                                    best_stageA = reext_stageA
                                    best_stageB = reext_stageB
                                    best_verdict, best_rec = compute_verdict(
                                        reext_stageB.precursor_score, reext_stageA.mature_score,
                                        reext_stageB.threshold_q95, reext_stageB.threshold_q99,
                                        mature_min=params.get("mature_min", 0.6),
                                    )
                                    best_rec = f"[Re-extracted +{flank}bp flank] {best_rec}"

                row = {
                    "input_id": seq_id, "seq_len": len(best_seq),
                    "stageA_mature_score": f"{best_stageA.mature_score:.4f}",
                    "stageA_mode": best_stageA.mode,
                    "stageA_5p_start": best_stageA.best_5p_start,
                    "stageA_5p_end": best_stageA.best_5p_end,
                    "stageA_3p_start": best_stageA.best_3p_start,
                    "stageA_3p_end": best_stageA.best_3p_end,
                    "stageA_notes": best_stageA.notes,
                    "stageB_precursor_score": f"{best_stageB.precursor_score:.4f}",
                    "stageB_threshold_q90": best_stageB.threshold_q90,
                    "stageB_threshold_q95": best_stageB.threshold_q95,
                    "stageB_threshold_q99": best_stageB.threshold_q99,
                    "extracted_start": best_stageB.extracted_start,
                    "extracted_end": best_stageB.extracted_end,
                    "stageB_notes": best_stageB.notes,
                    "verdict": best_verdict,
                    "recommendation": best_rec,
                    "reext_seq_len": len(best_seq) if best_seq is not full_seq else "",
                    "reext_stageB_score": f"{best_stageB.precursor_score:.4f}" if best_seq is not full_seq else "",
                }
                validate_rows.append(row)

                # Mature prediction
                if mature_ranker:
                    try:
                        pred = mature_ranker.predict_top1(
                            best_seq,
                            lengths=tuple(params.get("mature_lengths", [21, 22, 23, 24])),
                            max_per_arm=params.get("mature_max_per_arm", 30),
                            min_paired_context=params.get("mature_min_paired_context", 6),
                            loop_buffer=params.get("mature_loop_buffer", 0),
                            fallback_loop_buffer=params.get("mature_fallback_loop_buffer", 10),
                            fallback_max_per_arm=params.get("mature_fallback_max_per_arm", 120),
                            fallback_min_paired_context=params.get("mature_fallback_min_paired_context", 0),
                        )
                        if pred is not None:
                            mature_seqs.append({
                                "input_id": seq_id, "arm": pred["arm"],
                                "start": pred["start"], "end": pred["end"],
                                "len": pred["length"], "score": f"{pred['score']:.6f}",
                                "sequence": pred.get("mature_seq", ""),
                            })
                    except Exception:
                        pass
            except Exception:
                pass

        jobs[job_id]["validate_rows"] = validate_rows
        jobs[job_id]["mature_rows"] = mature_seqs
        if validate_rows:
            jobs[job_id]["tsv_path"] = _write_tsv(validate_rows, f"{job_id}_validate.tsv")
            jobs[job_id]["html_path"] = _write_html_report(validate_rows, f"{job_id}_validate.html")

        # Phase 3: Generate report
        jobs[job_id]["progress"] = "Generating report..."
        jobs[job_id]["done"] = total
        try:
            from mirpv_ng.make_report_seqonly import generate_seqonly_report
            report_dir = RESULTS_DIR / f"{job_id}_report"
            report_dir.mkdir(parents=True, exist_ok=True)
            score_tsv = Path(jobs[job_id]["tsv_path"]) if jobs[job_id].get("tsv_path") else None
            mature_tsv = None
            if mature_seqs:
                mature_tsv = RESULTS_DIR / f"{job_id}_mature.tsv"
                _write_tsv(mature_seqs, f"{job_id}_mature.tsv")
            if score_tsv and score_tsv.exists():
                generate_seqonly_report(
                    scored_tsv=score_tsv,
                    outdir=report_dir,
                    sample_id=params.get("sample_id", job_id[:8]),
                    mature_tsv=mature_tsv,
                    top_n=20,
                )
                html_files = list(report_dir.glob("*.html"))
                if html_files:
                    jobs[job_id]["html_path"] = str(html_files[0])
        except Exception as report_err:
            print(f"[report] Failed: {report_err}", file=sys.stderr)

        jobs[job_id]["progress"] = "Complete"
        jobs[job_id]["done"] = total
        jobs[job_id]["status"] = "done"
        # Fallback: if no HTML report was generated, create a simple one
        if not jobs[job_id].get("html_path"):
            all_rows = jobs[job_id].get("result_rows") or []
            vl = jobs[job_id].get("validate_rows") or []
            ml = jobs[job_id].get("mature_rows") or []
            combined = all_rows + [{"---section---": "VALIDATE"} ] + vl + [{"---section---": "MATURE"} ] + ml
            jobs[job_id]["html_path"] = _write_html_report(combined, f"{job_id}_full.html")
        print(f"[DEBUG {job_id}] DONE: {total} sequences", flush=True)

    except Exception as e:
        jobs[job_id]["status"] = "error"
        err_msg = str(e)
        jobs[job_id]["error"] = err_msg
        print(f"[DEBUG {job_id}] ERROR: {err_msg}", flush=True)
        import traceback; traceback.print_exc()


def _write_tsv(rows, name):
    if not rows:
        return None
    path = str(RESULTS_DIR / f"{uuid.uuid4().hex}_{name}")
    keys = sorted({k for r in rows for k in r.keys()})
    with open(path, "w") as f:
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore", delimiter="	")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in keys})
    return path


def _write_html_report(rows, name):
    if not rows:
        return None
    path = str(RESULTS_DIR / f"{uuid.uuid4().hex}_{name}")
    keys = sorted({k for r in rows for k in r.keys()})
    html = ["<html><head><title>miRPV-NG Report</title><style>body{font-family:sans-serif;margin:1rem}table{border-collapse:collapse;width:100%}th,td{border:1px solid #ccc;padding:4px 8px;text-align:left}th{background:#2c3e50;color:#fff}tr:nth-child(even){background:#f5f5f5}</style></head><body><h2>miRPV-NG Report</h2><table><tr>"]
    for k in keys:
        html.append(f"<th>{k}</th>")
    html.append("</tr>")
    for r in rows:
        html.append("<tr>" + "".join(f"<td>{r.get(k,'')}</td>" for k in keys) + "</tr>")
    html.append("</table></body></html>")
    Path(path).write_text("".join(html))
    return path


def _run_score_fasta_job(job_id: str, params: dict):
    try:
        jobs[job_id]["status"] = "running"
        jobs[job_id]["progress"] = "Starting..."
        jobs[job_id]["done"] = 0
        from mirpv_ng.classifier import HairpinClassifier, load_rf_model
        from mirpv_ng.features import read_fasta
        import csv as csv_mod

        jobs[job_id]["progress"] = "Loading model..."
        model_path = params.get("model_path", DEFAULT_PREMIRNA_MODEL)
        clf = HairpinClassifier(
            model_path=model_path,
            species=params.get("species", "hsa"),
            feature_set=params.get("feature_set", "extended"),
            max_hairpin_len=params.get("max_hairpin_len", 220),
            max_seq_only_len=params.get("max_seq_only_len", 5000),
            window_len=params.get("window_len", 100),
            step=params.get("step", 20),
            tier1_min_pairs=params.get("tier1_min_pairs", 18),
            tier1_min_mfe=params.get("tier1_min_mfe", -15.0),
            tier2_enabled=params.get("tier2"),
        )

        mature_ranker = None
        if params.get("predict_mature"):
            mature_path = params.get("mature_model_path", DEFAULT_MATURE_MODEL)
            if Path(mature_path).exists():
                from mirpv_ng.mature_model import MatureRanker
                mature_ranker = MatureRanker.load(mature_path)

        fasta_path = params.get("fasta_path")
        input_text = params.get("input_text")
        records = []
        if fasta_path and Path(fasta_path).exists():
            records = read_fasta(fasta_path)
        elif input_text:
            lines = input_text.strip().splitlines()
            seq_buf, current_id = [], "seq_1"
            for line in lines:
                line = line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if seq_buf:
                        records.append((current_id, "".join(seq_buf)))
                    seq_buf = []
                    current_id = line[1:].strip() or f"seq_{len(records)+1}"
                else:
                    seq_buf.append(line.upper().replace("T", "U"))
            if seq_buf:
                records.append((current_id, "".join(seq_buf)))

        if not records:
            jobs[job_id]["status"] = "error"
            jobs[job_id]["error"] = "No valid sequences found in input."
            return

        total = len(records)
        jobs[job_id]["progress"] = f"Scoring {total} sequences..."
        jobs[job_id]["total"] = total

        tsv_path = str(RESULTS_DIR / f"{job_id}_score_fasta.tsv")
        out_fh = open(tsv_path, "w", newline="")
        base_fields = [
            "input_id", "mode", "start", "end", "length",
            "rf_score", "pred_label", "mfe", "dotbracket", "hairpin_seq",
        ]
        mf = [
            "mature_arm", "mature_start", "mature_end", "mature_len",
            "mature_score", "mature_seq",
        ] if mature_ranker else []
        writer = csv_mod.DictWriter(out_fh, fieldnames=base_fields + mf, delimiter="\t", extrasaction="ignore")
        writer.writeheader()

        results = []
        for i, (seq_id, full_seq) in enumerate(records):
            if jobs[job_id].get("_stop"):
                break
            jobs[job_id]["progress"] = f"Scoring {i+1}/{total}: {seq_id[:50]}"
            jobs[job_id]["done"] = i

            full_seq_norm = full_seq.strip().upper().replace("T", "U")
            if not full_seq_norm:
                continue

            out = clf.score_sequence_record(f"seq_{i+1}", full_seq_norm)
            MIN_LEN, MAX_LEN = 60, max(params.get("max_hairpin_len", 220), 220)
            filtered = [r for r in out if MIN_LEN <= int(r.get("length", 0)) <= MAX_LEN]
            use = filtered if filtered else out

            def _score(r):
                try: return float(r.get("rf_score", "-inf"))
                except (TypeError, ValueError): return float("-inf")

            best = max(use, key=lambda r: (_score(r), int(r.get("length", 0))))
            rec = dict(best)
            try:
                s, e = int(rec["start"]), int(rec["end"])
                rec["hairpin_seq"] = full_seq_norm[s:e]
            except Exception:
                s, e = 0, len(full_seq_norm)
                rec["start"], rec["end"], rec["length"] = s, e, len(full_seq_norm)
                rec["hairpin_seq"] = full_seq_norm
            rec.setdefault("mfe", "NA")
            rec.setdefault("dotbracket", "NA")

            if mature_ranker:
                try: pred_label = int(rec.get("pred_label", 0))
                except Exception: pred_label = 0
                if pred_label == 1 or params.get("predict_mature_all"):
                    cand_seq = rec.get("hairpin_seq", "")
                    if cand_seq and len(cand_seq) >= 40:
                        try:
                            pred = mature_ranker.predict_top1(
                                cand_seq,
                                lengths=tuple(params.get("mature_lengths", [21, 22, 23, 24])),
                                max_per_arm=params.get("mature_max_per_arm", 30),
                                min_paired_context=params.get("mature_min_paired_context", 6),
                                loop_buffer=params.get("mature_loop_buffer", 0),
                                fallback_loop_buffer=params.get("mature_fallback_loop_buffer", 10),
                                fallback_max_per_arm=params.get("mature_fallback_max_per_arm", 120),
                                fallback_min_paired_context=params.get("mature_fallback_min_paired_context", 0),
                            )
                            if pred is not None:
                                rec.update({
                                    "mature_arm": pred["arm"],
                                    "mature_start": int(pred["start"]),
                                    "mature_end": int(pred["end"]),
                                    "mature_len": int(pred["length"]),
                                    "mature_score": f"{pred['score']:.6f}",
                                    "mature_seq": pred["mature_seq"],
                                })
                        except Exception:
                            pass

            rec["input_id"] = seq_id
            writer.writerow(rec)
            results.append(rec)

        out_fh.close()
        jobs[job_id]["tsv_path"] = tsv_path

        try:
            from mirpv_ng.make_report_seqonly import generate_seqonly_report
            outdir = RESULTS_DIR / job_id
            outdir.mkdir(exist_ok=True)
            generate_seqonly_report(
                scored_tsv=Path(tsv_path), outdir=outdir,
                sample_id=params.get("sample_id", "miRPV-Web Job"),
                mature_tsv=None, top_n=50,
            )
            jobs[job_id]["html_path"] = str(outdir / "report.html")
        except Exception as e:
            print(f"[web] report gen failed: {e}", flush=True)
            jobs[job_id]["html_path"] = None

        jobs[job_id]["result_rows"] = results
        jobs[job_id]["status"] = "done"
        jobs[job_id]["progress"] = "Complete"
        jobs[job_id]["done"] = total

    except Exception as e:
        jobs[job_id]["status"] = "error"
        jobs[job_id]["error"] = str(e)
        import traceback
        traceback.print_exc()


def _run_validate_seqonly_job(job_id: str, params: dict):
    try:
        jobs[job_id]["status"] = "running"
        jobs[job_id]["progress"] = "Starting..."
        jobs[job_id]["done"] = 0
        from mirpv_ng.seqonly_validate import (
            run_stage_a, run_stage_b, compute_verdict,
            parse_coords_from_header,
        )
        from mirpv_ng.features import run_rnafold
        from mirpv_ng.classifier import load_rf_model
        from Bio import SeqIO
        import csv as csv_mod

        jobs[job_id]["progress"] = "Loading models..."
        model_path = params.get("model_path", DEFAULT_PREMIRNA_MODEL)
        model_info = load_rf_model(model_path)
        model_info.model_path = model_path
        tier2_enabled = model_info.tier2_enabled

        mature_model = None
        if params.get("mature_model_path"):
            mp = params["mature_model_path"]
            if Path(mp).exists():
                from mirpv_ng.mature_model import MatureRanker
                mature_model = MatureRanker.load(mp)

        input_text = params.get("input_text", "")
        fasta_path = params.get("fasta_path")
        records = []
        if fasta_path and Path(fasta_path).exists():
            records = list(SeqIO.parse(fasta_path, "fasta"))
        elif input_text:
            import tempfile
            with tempfile.NamedTemporaryFile(mode="w", suffix=".fa", delete=False) as tf:
                tf.write(input_text)
                tf.flush()
                records = list(SeqIO.parse(tf.name, "fasta"))
                tf.close()
                try: Path(tf.name).unlink()
                except OSError: pass

        if not records:
            jobs[job_id]["status"] = "error"
            jobs[job_id]["error"] = "No valid sequences found in input."
            return

        total = len(records)
        jobs[job_id]["progress"] = f"Processing {total} sequences..."
        jobs[job_id]["total"] = total

        tsv_path = str(RESULTS_DIR / f"{job_id}_validate.tsv")
        out_fh = open(tsv_path, "w", newline="")
        fieldnames = [
            "input_id", "seq_len",
            "stageA_mature_score", "stageA_5p_start", "stageA_5p_end",
            "stageA_3p_start", "stageA_3p_end", "stageA_mode", "stageA_notes",
            "stageB_precursor_score", "stageB_threshold_q90", "stageB_threshold_q95",
            "stageB_threshold_q99", "extracted_start", "extracted_end",
            "verdict", "recommendation", "coords_parsed",
            "reext_seq_len", "reext_stageB_score",
        ]
        writer = csv_mod.DictWriter(out_fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()

        results = []
        for i, rec in enumerate(records):
            if jobs[job_id].get("_stop"):
                break
            jobs[job_id]["progress"] = f"Processing {i+1}/{total}: {rec.id[:50]}"
            jobs[job_id]["done"] = i

            seq_id, seq = rec.id, str(rec.seq).upper().replace("T", "U")
            coords = parse_coords_from_header(rec.description)

            struct, mfe = run_rnafold(seq)
            stageA = run_stage_a(seq, struct, mature_model)
            stageB = run_stage_b(seq, struct, mfe, model_info, model_path, stageA, tier2_enabled)

            verdict, recommendation = compute_verdict(
                stageB.precursor_score, stageA.mature_score,
                stageB.threshold_q95, stageB.threshold_q99,
                mature_min=params.get("mature_min", 0.6),
            )

            row = {
                "input_id": seq_id, "seq_len": len(seq),
                "stageA_mature_score": f"{stageA.mature_score:.4f}",
                "stageA_5p_start": stageA.best_5p_start,
                "stageA_5p_end": stageA.best_5p_end,
                "stageA_3p_start": stageA.best_3p_start,
                "stageA_3p_end": stageA.best_3p_end,
                "stageA_mode": stageA.mode,
                "stageA_notes": stageA.notes,
                "stageB_precursor_score": f"{stageB.precursor_score:.4f}",
                "stageB_threshold_q90": stageB.threshold_q90,
                "stageB_threshold_q95": stageB.threshold_q95,
                "stageB_threshold_q99": stageB.threshold_q99,
                "extracted_start": stageB.extracted_start,
                "extracted_end": stageB.extracted_end,
                "verdict": verdict,
                "recommendation": recommendation,
                "coords_parsed": str(coords is not None),
                "reext_seq_len": "", "reext_stageB_score": "",
            }
            writer.writerow(row)
            results.append(row)

        out_fh.close()
        jobs[job_id]["tsv_path"] = tsv_path
        jobs[job_id]["result_rows"] = results
        jobs[job_id]["status"] = "done"
        jobs[job_id]["progress"] = "Complete"
        jobs[job_id]["done"] = total

    except Exception as e:
        jobs[job_id]["status"] = "error"
        jobs[job_id]["error"] = str(e)
        import traceback
        traceback.print_exc()


@app.route("/")
def index():
    return render_template("index.html")


@app.route("/api/verify", methods=["POST"])
def api_verify():
    data = request.get_json(force=True) or {}
    email = (data.get("email") or "").strip().lower()
    if not email or not re.match(r"^[^\s@]+@[^\s@]+\.[^\s@]+$", email):
        return jsonify({"ok": False, "error": "Please enter a valid email address."}), 400
    code = f"{secrets.randbelow(900000) + 100000:06d}"
    sessions[email] = {"code": code, "verified": False, "attempts": 0, "created": time.time()}
    return jsonify({"ok": True, "code": code, "message": "Enter the code shown below to verify."})


@app.route("/api/verify/confirm", methods=["POST"])
def api_verify_confirm():
    data = request.get_json(force=True) or {}
    email = (data.get("email") or "").strip().lower()
    code = (data.get("code") or "").strip()
    sess = sessions.get(email)
    if not sess:
        return jsonify({"ok": False, "error": "Session expired. Request a new code."}), 400
    if sess.get("_banned"):
        return jsonify({"ok": False, "error": "Too many failed attempts. Try again later."}), 429
    if code == sess["code"]:
        sess["verified"] = True
        return jsonify({"ok": True})
    else:
        sess["attempts"] = sess.get("attempts", 0) + 1
        if sess["attempts"] >= 5:
            sess["_banned"] = True
            return jsonify({"ok": False, "error": "Too many failed attempts. Try again later."}), 429
        return jsonify({"ok": False, "error": f"Incorrect code. {5 - sess['attempts']} attempts remaining."}), 400


@app.route("/api/score-fasta", methods=["POST"])
def api_score_fasta():
    email = (request.form.get("email") or "").strip().lower()
    sess = sessions.get(email)
    if not sess or not sess.get("verified"):
        return jsonify({"ok": False, "error": "Please verify your email first."}), 403

    input_text = (request.form.get("input_text") or "").strip()
    _up = request.files.get("fasta_file")
    if not input_text and not (_up and _up.filename):
        return jsonify({"ok": False, "error": "Please paste sequences or upload a FASTA file."}), 400

    fasta_path = None
    uploaded = request.files.get("fasta_file")
    if uploaded and uploaded.filename:
        fasta_path = str(UPLOADS_DIR / f"{uuid.uuid4().hex}_{uploaded.filename}")
        uploaded.save(fasta_path)
        input_text = None

    custom_model = None
    mu = request.files.get("premirna_model")
    if mu and mu.filename and mu.filename.lower().endswith(".pkl") and (mu.content_length or 0) < 200 * 1024 * 1024:
        custom_model = str(MODELS_DIR / f"custom_{uuid.uuid4().hex}.pkl")
        mu.save(custom_model)

    mature_model_path = None
    mu2 = request.files.get("mature_model")
    if mu2 and mu2.filename and mu2.filename.lower().endswith(".pkl") and (mu2.content_length or 0) < 200 * 1024 * 1024:
        mature_model_path = str(MODELS_DIR / f"custom_{uuid.uuid4().hex}_mature.pkl")
        mu2.save(mature_model_path)

    job_id = uuid.uuid4().hex
    params = {
        "input_text": input_text, "fasta_path": fasta_path,
        "model_path": custom_model or DEFAULT_PREMIRNA_MODEL,
        "mature_model_path": mature_model_path or (DEFAULT_MATURE_MODEL if request.form.get("predict_mature") else None),
        "species": request.form.get("species", "hsa"),
        "feature_set": request.form.get("feature_set", "extended"),
        "max_hairpin_len": int(request.form.get("max_hairpin_len", 220)),
        "max_seq_only_len": int(request.form.get("max_seq_only_len", 5000)),
        "window_len": int(request.form.get("window_len", 100)),
        "step": int(request.form.get("step", 20)),
        "tier1_min_pairs": int(request.form.get("tier1_min_pairs", 18)),
        "tier1_min_mfe": float(request.form.get("tier1_min_mfe", -15.0)),
        "tier2": None,
        "predict_mature": request.form.get("predict_mature") == "true",
        "predict_mature_all": request.form.get("predict_mature_all") == "true",
        "mature_lengths": [int(x) for x in request.form.get("mature_lengths", "21,22,23,24").split(",") if x.strip()],
        "mature_max_per_arm": int(request.form.get("mature_max_per_arm", 30)),
        "mature_min_paired_context": int(request.form.get("mature_min_paired_context", 6)),
        "mature_loop_buffer": int(request.form.get("mature_loop_buffer", 0)),
        "mature_fallback_loop_buffer": int(request.form.get("mature_fallback_loop_buffer", 10)),
        "mature_fallback_max_per_arm": int(request.form.get("mature_fallback_max_per_arm", 120)),
        "mature_fallback_min_paired_context": int(request.form.get("mature_fallback_min_paired_context", 0)),
        "sample_id": request.form.get("sample_id", f"score_{job_id[:8]}"),
    }
    t2 = request.form.get("tier2")
    if t2 == "on": params["tier2"] = True
    elif t2 == "off": params["tier2"] = False

    entry = {"status": "queued", "mode": "score-fasta", "email": email,
             "created": time.time(), "progress": "Queued",
             "total": 0, "done": 0, "result_rows": None,
             "tsv_path": None, "html_path": None, "error": None}
    with jobs_lock:
        jobs[job_id] = entry
    try:
        t = threading.Thread(target=_run_score_fasta_job, args=(job_id, params), daemon=True)
        t.start()
    except Exception as thread_err:
        jobs[job_id]["status"] = "error"
        jobs[job_id]["error"] = f"Failed to start job: {thread_err}"
    return jsonify({"ok": True, "job_id": job_id})


@app.route("/api/validate-seqonly", methods=["POST"])
def api_validate_seqonly():
    email = (request.form.get("email") or "").strip().lower()
    sess = sessions.get(email)
    if not sess or not sess.get("verified"):
        return jsonify({"ok": False, "error": "Please verify your email first."}), 403

    input_text = (request.form.get("input_text") or "").strip()
    _up = request.files.get("fasta_file")
    if not input_text and not (_up and _up.filename):
        return jsonify({"ok": False, "error": "Please paste sequences or upload a FASTA file."}), 400

    fasta_path = None
    uploaded = request.files.get("fasta_file")
    if uploaded and uploaded.filename:
        fasta_path = str(UPLOADS_DIR / f"{uuid.uuid4().hex}_{uploaded.filename}")
        uploaded.save(fasta_path)
        input_text = None

    custom_model = None
    mu = request.files.get("premirna_model")
    if mu and mu.filename and mu.filename.lower().endswith(".pkl") and (mu.content_length or 0) < 200 * 1024 * 1024:
        custom_model = str(MODELS_DIR / f"custom_{uuid.uuid4().hex}.pkl")
        mu.save(custom_model)

    mature_model_path = None
    mu2 = request.files.get("mature_model")
    if mu2 and mu2.filename and mu2.filename.lower().endswith(".pkl") and (mu2.content_length or 0) < 200 * 1024 * 1024:
        mature_model_path = str(MODELS_DIR / f"custom_{uuid.uuid4().hex}_mature.pkl")
        mu2.save(mature_model_path)

    job_id = uuid.uuid4().hex
    params = {
        "input_text": input_text, "fasta_path": fasta_path,
        "model_path": custom_model or DEFAULT_PREMIRNA_MODEL,
        "mature_model_path": mature_model_path,
        "mature_min": float(request.form.get("mature_min", 0.6)),
        "sample_id": request.form.get("sample_id", f"validate_{job_id[:8]}"),
    }
    entry = {"status": "queued", "mode": "validate-seqonly", "email": email,
             "created": time.time(), "progress": "Queued",
             "total": 0, "done": 0, "result_rows": None,
             "tsv_path": None, "html_path": None, "error": None}
    with jobs_lock:
        jobs[job_id] = entry
    try:
        t = threading.Thread(target=_run_validate_seqonly_job, args=(job_id, params), daemon=True)
        t.start()
    except Exception as thread_err:
        jobs[job_id]["status"] = "error"
        jobs[job_id]["error"] = f"Failed to start job: {thread_err}"
    return jsonify({"ok": True, "job_id": job_id})


def _serialize_rows(rows):
    if not rows:
        return []
    out = []
    for r in rows:
        if not isinstance(r, dict):
            continue
        rec = {}
        for k, v in r.items():
            if v is None:
                rec[k] = ""
            elif hasattr(v, "item"):  # numpy types
                vv = v.item()
                if isinstance(vv, float):
                    rec[k] = f"{vv:.6f}"
                elif isinstance(vv, int):
                    rec[k] = str(vv)
                else:
                    rec[k] = str(vv)
            elif isinstance(v, float):
                rec[k] = f"{v:.6f}"
            elif isinstance(v, int) and k not in ("start", "end", "length", "mature_start", "mature_end", "mature_len", "seq_len", "stageA_5p_start", "stageA_5p_end", "stageA_3p_start", "stageA_3p_end", "extracted_start", "extracted_end", "reext_seq_len", "reext_stageB_score"):
                rec[k] = str(v)
            else:
                rec[k] = str(v)
        out.append(rec)
    return out

@app.route("/api/job/<job_id>")
def api_job_status(job_id: str):
    with jobs_lock:
        job = jobs.get(job_id)
    if not job:
        return jsonify({"ok": False, "error": "Job not found."}), 404
    mode = job.get("mode", "")
    step_map = {"pipeline": "Full Pipeline", "score-fasta": "Score-Fasta", "validate-seqonly": "Validate-SequenceOnly"}
    resp = {
        "ok": True, "status": job["status"], "mode": mode,
        "step": step_map.get(mode, mode),
        "progress": job["progress"], "total": job.get("total", 0),
        "done": job.get("done", 0), "error": job.get("error"),
    }
    if job["status"] == "done":
        rows = job.get("result_rows") or []
        serialized = _serialize_rows(rows)
        resp["result_rows"] = serialized
        resp["has_html"] = job.get("html_path") is not None
        resp["validate_rows"] = _serialize_rows(job.get("validate_rows") or [])
        resp["mature_rows"] = _serialize_rows(job.get("mature_rows") or [])
        resp["best_rows"] = _serialize_rows(job.get("best_rows") or [])
        resp["structures"] = job.get("structures") or []
        if mode == "score-fasta":
            resp["validate_rows"] = resp.get("validate_rows", [])
            resp["mature_rows"] = [r for r in serialized if r.get("mature_score")] or resp.get("mature_rows", [])
        elif mode == "validate-seqonly":
            resp["validate_rows"] = serialized or resp.get("validate_rows", [])
            resp["mature_rows"] = resp.get("mature_rows", [])
        # pipeline mode: return all three arrays as-is
    return jsonify(resp)


@app.route("/api/result/<job_id>/<fmt>")
def api_download_result(job_id: str, fmt: str):
    with jobs_lock:
        job = jobs.get(job_id)
    if not job:
        return jsonify({"ok": False, "error": "Job not found."}), 404
    if fmt == "tsv" and job.get("tsv_path"):
        return send_file(job["tsv_path"], mimetype="text/tab-separated-values",
                         as_attachment=True, download_name=f"{job_id}_{job['mode']}.tsv")
    elif fmt == "html" and job.get("html_path"):
        return send_file(job["html_path"], mimetype="text/html",
                         as_attachment=True, download_name=f"{job_id}_report.html")
    return jsonify({"ok": False, "error": "Not available yet."}), 404



@app.route("/api/match-known", methods=["POST"])
def api_match_known():
    """Match predicted mature sequences against a known miRNA database (miRBase/MirGeneDB FASTA)."""
    try:
        from Bio import SeqIO
        from difflib import SequenceMatcher

        job_id = (request.form.get("job_id") or "").strip()
        if not job_id:
            return jsonify({"ok": False, "error": "Missing job_id"}), 400

        with jobs_lock:
            job = jobs.get(job_id)
        if not job:
            return jsonify({"ok": False, "error": "Job not found."}), 404

        # Get threshold
        threshold = float(request.form.get("threshold", 0.95))
        if threshold < 0.5:
            threshold = 0.5
        if threshold > 1.0:
            threshold = 1.0

        # Get uploaded known miRNA FASTA
        known_file = request.files.get("known_fasta")
        if not known_file or not known_file.filename:
            return jsonify({"ok": False, "error": "Upload a known miRNA FASTA file."}), 400

        import tempfile, uuid as _uuid
        known_path = str(UPLOADS_DIR / f"known_{_uuid.uuid4().hex}_{known_file.filename}")
        known_file.save(known_path)

        # Load known sequences: header -> sequence
        known_seqs = {}
        for rec in SeqIO.parse(known_path, "fasta"):
            known_seqs[rec.id] = str(rec.seq).upper().replace("T", "U")

        # Collect query sequences from job results (mature_rows + validate_rows)
        queries = []
        mature_rows = job.get("mature_rows") or []
        for r in mature_rows:
            seq = r.get("sequence") or r.get("mature_seq") or ""
            if seq and len(seq) >= 16:
                queries.append({
                    "query_id": r.get("input_id") or r.get("id", ""),
                    "query_seq": seq.upper().replace("T", "U"),
                    "query_arm": r.get("arm", ""),
                    "query_score": r.get("score") or r.get("mature_score", ""),
                })

        # Also check validate_rows for extracted sequences
        validate_rows = job.get("validate_rows") or []
        for r in validate_rows:
            verdict = r.get("verdict", "")
            if verdict in ("HIGH_CONFIDENCE", "MEDIUM_CONFIDENCE"):
                extracted_start = int(r.get("extracted_start", 0))
                extracted_end = int(r.get("extracted_end", 0))
                if extracted_end > extracted_start:
                    full_seq = r.get("hairpin_seq", "")
                    if not full_seq:
                        continue
                    seq = full_seq[extracted_start:extracted_end]
                    if seq and len(seq) >= 16:
                        queries.append({
                            "query_id": r.get("input_id", ""),
                            "query_seq": seq,
                            "query_arm": "extracted",
                            "query_score": r.get("stageB_precursor_score", ""),
                        })

        if not queries:
            return jsonify({"ok": False, "error": "No sequences available to match. Run pipeline first."}), 400

        # Match each query against known DB
        # Build index: for efficiency, only compare sequences of similar length
        known_items = list(known_seqs.items())
        results = []

        for q in queries:
            qseq = q["query_seq"]
            best_match = None
            best_identity = 0.0

            for known_id, known_seq in known_items:
                # Length filter: only compare within +/- 4 nt
                if abs(len(qseq) - len(known_seq)) > 4:
                    continue
                # Quick check: reverse complement similarity (miRNAs can be from opposite arm)
                sm = SequenceMatcher(None, qseq, known_seq)
                identity = sm.ratio()
                # Also check reverse complement
                complement = {"A":"U","U":"A","C":"G","G":"C","N":"N"}
                revcomp = "".join(complement.get(b, b) for b in reversed(known_seq))
                sm2 = SequenceMatcher(None, qseq, revcomp)
                identity = max(identity, sm2.ratio())

                if identity > best_identity:
                    best_identity = identity
                    best_match = known_id

            if best_match and best_identity >= threshold:
                results.append({
                    "query_id": q["query_id"],
                    "query_seq": qseq,
                    "query_arm": q["query_arm"],
                    "query_score": q["query_score"],
                    "known_id": best_match,
                    "known_seq": known_seqs[best_match],
                    "identity": round(best_identity, 4),
                    "match_len": len(qseq),
                })

        # Sort by identity descending
        results.sort(key=lambda x: x["identity"], reverse=True)

        # Store in job
        jobs[job_id]["known_matches"] = results

        return jsonify({"ok": True, "matches": results, "total": len(results)})

    except Exception as e:
        import traceback; traceback.print_exc()
        return jsonify({"ok": False, "error": str(e)}), 500
# ─────────────────────────────────────────────────────────────────────────────
# Unified run-pipeline endpoint (dispatches to score-fasta or validate-seqonly
# based on the "mode" form field)
# ─────────────────────────────────────────────────────────────────────────────
@app.route("/api/run-pipeline", methods=["POST"])
def api_run_pipeline():
    email = (request.form.get("email") or "").strip().lower()
    sess = sessions.get(email)
    if not sess or not sess.get("verified"):
        return jsonify({"ok": False, "error": "Please verify your email first."}), 403

    input_text = (request.form.get("input_text") or "").strip()
    _up = request.files.get("fasta_file")
    if not input_text and not (_up and _up.filename):
        return jsonify({"ok": False, "error": "Please paste sequences or upload a FASTA file."}), 400

    mode = (request.form.get("mode") or "pipeline").strip().lower()
    if mode not in ("pipeline", "score-fasta", "validate-seqonly"):
        mode = "pipeline"

    fasta_path = None
    uploaded = request.files.get("fasta_file")
    if uploaded and uploaded.filename:
        fasta_path = str(UPLOADS_DIR / f"{uuid.uuid4().hex}_{uploaded.filename}")
        uploaded.save(fasta_path)
        input_text = None

    custom_model = None
    mu = request.files.get("premirna_model")
    if mu and mu.filename and mu.filename.lower().endswith(".pkl"):
        custom_model = str(MODELS_DIR / f"custom_{uuid.uuid4().hex}.pkl")
        mu.save(custom_model)

    mature_model_path = None
    mu2 = request.files.get("mature_model")
    if mu2 and mu2.filename and mu2.filename.lower().endswith(".pkl"):
        mature_model_path = str(MODELS_DIR / f"custom_{uuid.uuid4().hex}_mature.pkl")
        mu2.save(mature_model_path)

    genome_path = None
    gu = request.files.get("genome_fasta")
    if gu and gu.filename:
        genome_path = str(UPLOADS_DIR / f"genome_{uuid.uuid4().hex}_{gu.filename}")
        gu.save(genome_path)

    genome_flank = int(request.form.get("genome_flank", 30))

    sample_id = (request.form.get("sample_id") or "").strip() or f"job_{uuid.uuid4().hex[:8]}"

    if mode == "pipeline":
        p = {
            "input_text": input_text, "fasta_path": fasta_path,
            "model_path": custom_model or DEFAULT_PREMIRNA_MODEL,
            "mature_model_path": mature_model_path or DEFAULT_MATURE_MODEL,
            "species": request.form.get("species", "hsa"),
            "feature_set": request.form.get("feature_set", "extended"),
            "max_hairpin_len": int(request.form.get("max_hairpin_len", 220)),
            "max_seq_only_len": int(request.form.get("max_seq_only_len", 5000)),
            "window_len": int(request.form.get("window_len", 100)),
            "step": int(request.form.get("step", 20)),
            "tier1_min_pairs": int(request.form.get("tier1_min_pairs", 18)),
            "tier1_min_mfe": float(request.form.get("tier1_min_mfe", -15.0)),
            "tier2": True if (request.form.get("tier2", "on").strip()) == "on" else False,
            "genome_path": genome_path,
            "genome_flank": genome_flank,
            "predict_mature": True,
            "predict_mature_all": False,
            "mature_lengths": [21, 22, 23, 24],
            "mature_max_per_arm": 30,
            "mature_min_paired_context": 6,
            "mature_loop_buffer": 0,
            "mature_fallback_loop_buffer": 10,
            "mature_fallback_max_per_arm": 120,
            "mature_fallback_min_paired_context": 0,
            "sample_id": sample_id,
        }
        entry = {"status": "queued", "mode": "pipeline", "email": email,
                 "created": time.time(), "progress": "Queued",
                 "total": 0, "done": 0, "result_rows": None,
                 "validate_rows": None, "mature_rows": None,
                 "tsv_path": None, "html_path": None, "error": None}
        with jobs_lock:
            jobs[job_id := uuid.uuid4().hex] = entry
        try:
            t = threading.Thread(target=_run_full_pipeline_job, args=(job_id, p), daemon=True)
            t.start()
        except Exception as thread_err:
            jobs[job_id]["status"] = "error"
            jobs[job_id]["error"] = f"Failed to start job: {thread_err}"
        return jsonify({"ok": True, "job_id": job_id})

    if mode == "score-fasta":
        t2 = request.form.get("tier2", "on").strip()
        params = {
            "input_text": input_text, "fasta_path": fasta_path,
            "model_path": custom_model or DEFAULT_PREMIRNA_MODEL,
            "mature_model_path": mature_model_path or (DEFAULT_MATURE_MODEL if request.form.get("predict_mature") == "true" else None),
            "species": request.form.get("species", "hsa"),
            "feature_set": request.form.get("feature_set", "extended"),
            "max_hairpin_len": int(request.form.get("max_hairpin_len", 220)),
            "max_seq_only_len": int(request.form.get("max_seq_only_len", 5000)),
            "window_len": int(request.form.get("window_len", 100)),
            "step": int(request.form.get("step", 20)),
            "tier1_min_pairs": int(request.form.get("tier1_min_pairs", 18)),
            "tier1_min_mfe": float(request.form.get("tier1_min_mfe", -15.0)),
            "tier2": True if t2 == "on" else (False if t2 == "off" else None),
            "predict_mature": request.form.get("predict_mature") == "true",
            "predict_mature_all": request.form.get("predict_mature_all") == "true",
            "mature_lengths": [int(x) for x in request.form.get("mature_lengths", "21,22,23,24").split(",") if x.strip().isdigit()],
            "mature_max_per_arm": int(request.form.get("mature_max_per_arm", 30)),
            "mature_min_paired_context": int(request.form.get("mature_min_paired_context", 6)),
            "mature_loop_buffer": int(request.form.get("mature_loop_buffer", 0)),
            "mature_fallback_loop_buffer": int(request.form.get("mature_fallback_loop_buffer", 10)),
            "mature_fallback_max_per_arm": int(request.form.get("mature_fallback_max_per_arm", 120)),
            "mature_fallback_min_paired_context": int(request.form.get("mature_fallback_min_paired_context", 0)),
            "sample_id": sample_id,
        }
        entry = {"status": "queued", "mode": "score-fasta", "email": email,
                 "created": time.time(), "progress": "Queued",
                 "total": 0, "done": 0, "result_rows": None,
                 "tsv_path": None, "html_path": None, "error": None}
        with jobs_lock:
            jobs[job_id := uuid.uuid4().hex] = entry
        try:
            t = threading.Thread(target=_run_score_fasta_job, args=(job_id, params), daemon=True)
            t.start()
        except Exception as thread_err:
            jobs[job_id]["status"] = "error"
            jobs[job_id]["error"] = f"Failed to start job: {thread_err}"
        return jsonify({"ok": True, "job_id": job_id})

    else:  # validate-seqonly
        params = {
            "input_text": input_text, "fasta_path": fasta_path,
            "model_path": custom_model or DEFAULT_PREMIRNA_MODEL,
            "mature_model_path": mature_model_path,
            "mature_min": float(request.form.get("mature_min", 0.6)),
            "sample_id": sample_id,
        }
        entry = {"status": "queued", "mode": "validate-seqonly", "email": email,
                 "created": time.time(), "progress": "Queued",
                 "total": 0, "done": 0, "result_rows": None,
                 "tsv_path": None, "html_path": None, "error": None}
        with jobs_lock:
            jobs[job_id := uuid.uuid4().hex] = entry
        try:
            t = threading.Thread(target=_run_validate_seqonly_job, args=(job_id, params), daemon=True)
            t.start()
        except Exception as thread_err:
            jobs[job_id]["status"] = "error"
            jobs[job_id]["error"] = f"Failed to start job: {thread_err}"
        return jsonify({"ok": True, "job_id": job_id})

if __name__ == "__main__":
    app.run(host="0.0.0.0", port=int(os.environ.get("PORT", 8080)), debug=False)
