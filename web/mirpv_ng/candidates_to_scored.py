from __future__ import annotations

"""
mirpv_ng/candidates_to_scored.py

sRNA-seq mode — Stage after harvesting (Peak+Pad) and sequence excision.
Uses Multiprocessing for parallel scoring.

Inputs:
  - candidates.tsv : metadata for each excised window
  - candidates.fa  : sequences for each excised window
  - RF model (.pkl)

Outputs:
  - candidates.scored.tsv
  - qc_stage2.json
  - rejects.tsv
"""

import argparse
import csv
import json
import math
import multiprocessing
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

# Force fork start method for ProcessPoolExecutor (more reliable than forkserver on Python 3.14)
try:
    multiprocessing.set_start_method("fork", force=True)
except RuntimeError:
    pass  # Already set

from .classifier import HairpinClassifier, generate_windows, compute_feature_vector
from .features import read_fasta
from .parallel import run_rnafold_batch
from .tier_filters import tier1_energy_filter, tier2_geometry_filter, TierConfig, Tier2Config, GeometryConfig
from .geom_hairpin_finder import find_hairpins
import numpy as np
import joblib


REJECTS_HEADER = [
    "sample_id", "stage", "chrom", "start", "end", "strand", "island_id", "peak_center",
    "anchor_type", "reject_id", "reason", "metric", "value", "threshold", "action", "notes"
]

# --- Global worker variable ---
_WORKER_CLF = None


@dataclass
class CandidateMeta:
    candidate_id: str
    sample_id: str
    chrom: str
    start0: int
    end0: int
    strand: str
    peak_center0: int
    pad: int
    island_id: str
    anchor_type: str
    depth_raw: int
    cpm: float
    len_mode: int
    frac_20_24: float
    dominance: float
    prec5p: float
    start_entropy: float
    repeat_class: str
    row: Dict[str, str]


def _ensure_rejects_header(rejects_path: Path) -> None:
    if rejects_path.exists() and rejects_path.stat().st_size > 0:
        return
    rejects_path.parent.mkdir(parents=True, exist_ok=True)
    with rejects_path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(REJECTS_HEADER)


def _log_reject_direct(writer, meta: CandidateMeta, reason: str, notes: str = ""):
    """Helper to write reject row dictionary for the main process."""
    return {
        "sample_id": meta.sample_id,
        "stage": "SCORE_CANDIDATE",
        "chrom": meta.chrom,
        "start": str(meta.start0),
        "end": str(meta.end0),
        "strand": meta.strand,
        "island_id": meta.island_id or "",
        "peak_center": str(meta.peak_center0) or "",
        "anchor_type": meta.anchor_type or "",
        "reject_id": meta.candidate_id or "",
        "reason": reason,
        "metric": "classifier_candidates",
        "value": "0",
        "threshold": ">=1",
        "action": "Reject",
        "notes": notes
    }


def _read_candidates_tsv(path: Path) -> List[CandidateMeta]:
    metas: List[CandidateMeta] = []
    with path.open("r", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        required = [
            "candidate_id", "sample_id", "chrom", "start0", "end0", "strand",
            "peak_center0", "pad", "island_id", "anchor_type",
            "depth_raw", "cpm", "len_mode", "frac_20_24", "dominance", "prec5p", "start_entropy",
            "repeat_class",
        ]
        # Allow missing columns if files are from older versions, but warn?
        # For now, strict check as per original code
        missing = [c for c in required if c not in (reader.fieldnames or [])]
        if missing:
            raise ValueError(f"candidates.tsv missing columns: {missing}")

        for row in reader:
            metas.append(CandidateMeta(
                candidate_id=row["candidate_id"],
                sample_id=row["sample_id"],
                chrom=row["chrom"],
                start0=int(row["start0"]),
                end0=int(row["end0"]),
                strand=row["strand"],
                peak_center0=int(row["peak_center0"]),
                pad=int(row["pad"]),
                island_id=row["island_id"],
                anchor_type=row["anchor_type"],
                depth_raw=int(float(row["depth_raw"])),
                cpm=float(row["cpm"]),
                len_mode=int(float(row["len_mode"])),
                frac_20_24=float(row["frac_20_24"]),
                dominance=float(row["dominance"]),
                prec5p=float(row["prec5p"]),
                start_entropy=float(row["start_entropy"]),
                repeat_class=row.get("repeat_class", "None") or "None",
                row=row,
            ))
    return metas


def _pick_best_candidate(cands: List[Dict]) -> Optional[Dict]:
    best = None
    best_score = -1.0
    for c in cands:
        try:
            s = float(c.get("rf_score", float("nan")))
        except Exception:
            continue
        if math.isnan(s):
            continue
        if s > best_score:
            best_score = s
            best = c
    return best


def _to_genomic_coords(meta: CandidateMeta, local_start: int, local_end: int) -> Tuple[int, int]:
    if meta.strand == "+":
        return meta.start0 + local_start, meta.start0 + local_end
    hp_start0 = meta.end0 - local_end
    hp_end0 = meta.end0 - local_start
    return hp_start0, hp_end0


# --- Worker Functions ---

def _init_worker(
    model_path: str,
    species: str,
    feature_set: str,
    max_hairpin_len: int,
    max_seq_only_len: int,
    window_len: int,
    step: int,
    tier1_min_pairs: int,
    tier1_min_mfe: float,
    tier2_enabled: bool
):
    """Initialize the classifier once per worker process."""
    global _WORKER_CLF
    _WORKER_CLF = HairpinClassifier(
        model_path=model_path,
        species=species,
        feature_set=feature_set,
        max_hairpin_len=max_hairpin_len,
        max_seq_only_len=max_seq_only_len,
        window_len=window_len,
        step=step,
        tier1_min_pairs=tier1_min_pairs,
        tier1_min_mfe=tier1_min_mfe,
        tier2_enabled=tier2_enabled,
    )


# ─────────────────────────────────────────────────────────────────────────────
# FIX-2026-06-15: Top-level worker functions for ProcessPoolExecutor.
# These MUST live at module level so they can be pickled (spawn/fork on
# Python 3.14 will not pickle closure-captured globals or nested funcs).
# Each takes only primitive args + the global _WORKER_CLF (set by _init_worker).
# ─────────────────────────────────────────────────────────────────────────────

def _worker_score_window(args):
    """
    Stage B worker: tier1 filter + find_hairpins for ONE window.
    Input : (cand_idx, win_start, wseq, struct, mfe)
    Output: list of (cand_idx, win_start, hp_start, hp_end) tuples
            (one per hairpin found, or empty list if filtered out).
    """
    cand_idx, win_start, wseq, struct, mfe = args
    global _WORKER_CLF
    if _WORKER_CLF is None:
        raise RuntimeError("Worker classifier not initialized")

    if not tier1_energy_filter(wseq, struct, mfe, _WORKER_CLF.tier_cfg):
        return []
    hairpins = find_hairpins(wseq, struct)
    return [(cand_idx, win_start, hp.start, hp.end) for hp in hairpins]


def _worker_score_hairpin(args):
    """
    Stage C worker: feature extraction + RF predict for ONE hairpin.
    Input : (cand_idx, win_start, hp_start, hp_end, wseq, struct, mfe)
    Output: dict with rf_score, pred_label, mfe, struct, mode, start, end, length
            (or None if the hairpin is degenerate).
    """
    cand_idx, win_start, hp_start, hp_end, wseq, struct, mfe = args
    global _WORKER_CLF
    if _WORKER_CLF is None:
        raise RuntimeError("Worker classifier not initialized")
    clf = _WORKER_CLF

    hp_seq = wseq[hp_start:hp_end]
    if not hp_seq:
        return None

    # FIX-2: slice struct from window (no re-fold)
    hp_struct = struct[hp_start:hp_end]
    win_pairs = max(1, struct.count("("))
    hp_pairs = max(0, hp_struct.count("("))
    hp_mfe = mfe * (hp_pairs / win_pairs) if win_pairs > 0 else mfe

    tier2_geom_pass = 1.0  # geometry already accepted by find_hairpins; keep for parity
    feats = compute_feature_vector(
        hp_seq,
        feature_set=clf.feature_set,
        tier2_enabled=clf.tier2_enabled,
        struct=hp_struct, mfe=hp_mfe,
    )
    feats["tier2_geom_pass"] = tier2_geom_pass
    if "mfe" not in feats:
        feats["mfe"] = hp_mfe

    x = np.array([feats.get(col, 0.0) for col in clf.feature_cols], dtype=float).reshape(1, -1)
    proba = float(clf.model_info.model.predict_proba(x)[0, 1])

    return {
        "cand_idx": cand_idx,
        "input_id": f"cand_{cand_idx}",
        "mode": "scan",
        "start": win_start + hp_start,
        "end": win_start + hp_end,
        "length": hp_end - hp_start,
        "rf_score": proba,
        "pred_label": int(proba >= clf.decision_threshold),
        "mfe": hp_mfe,
        "dotbracket": hp_struct,
    }




_FOLD_CACHE: Dict[str, Tuple[str, float]] = {}


def _feat_worker(key):
    hp_seq, hp_struct, hp_mfe = key
    clf = _WORKER_CLF
    if not hp_seq:
        return [0.0] * len(clf.feature_cols)
    feats = compute_feature_vector(hp_seq, feature_set=clf.feature_set, tier2_enabled=clf.tier2_enabled,
                                   struct=hp_struct, mfe=hp_mfe)
    feats["tier2_geom_pass"] = 1.0
    if "mfe" not in feats:
        feats["mfe"] = hp_mfe
    return [float(feats.get(col, 0.0)) for col in clf.feature_cols]


def _features_parallel(keys, clf, threads):
    """Feature vectors for unique hairpins; uses fork()ed workers that inherit clf."""
    global _WORKER_CLF
    _WORKER_CLF = clf
    if threads <= 1 or len(keys) < 2000:
        return [_feat_worker(k) for k in keys]
    ctx = multiprocessing.get_context("fork")
    with ctx.Pool(processes=threads) as pool:
        return pool.map(_feat_worker, keys, chunksize=max(64, len(keys) // (threads * 8) or 1))


def run_candidates_to_scored(args: argparse.Namespace) -> int:
    global _WORKER_CLF
    candidates_tsv = Path(args.candidates_tsv)
    candidates_fa = Path(args.candidates_fa)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    rejects_path = outdir / "rejects.tsv"
    _ensure_rejects_header(rejects_path)

    # 1. Read Inputs
    print("[candidates-to-scored] Reading inputs...")
    metas = _read_candidates_tsv(candidates_tsv)
    seqs = dict(read_fasta(str(candidates_fa)))

    # 2. Validation
    missing_fa = [m.candidate_id for m in metas if m.candidate_id not in seqs]
    if missing_fa:
        # Log first 25 missing
        with rejects_path.open("a", encoding="utf-8", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            for cid in missing_fa[:25]:
                # Minimal construction to reuse existing log function logic manualy
                w.writerow([
                    args.sample_id or "NA", "SCORE_CANDIDATE", ".", "-1", "-1", ".", 
                    "", "", "", cid, "MissingFASTARecord", "candidate_id", cid, 
                    "present", "Reject", f"candidates_fa={candidates_fa}"
                ])
        raise RuntimeError(f"{len(missing_fa)} candidate_ids missing from candidates.fa")

    # 3. Prepare flat window list (FIX-2026-06-15: 4-stage pipeline).
    # Stage A folds ALL windows in one RNAfold batch; Stages B/C run in parallel.
    # We process candidates in "pages" of N to bound memory.
    PAGE_SIZE = max(100, int(getattr(args, "page_size", 50000)))
    out_path = outdir / "candidates.scored.tsv"
    base_cols = list(metas[0].row.keys()) if metas else []
    score_cols = [
        "best_mode", "local_hp_start", "local_hp_end",
        "hp_start0", "hp_end0", "hp_len", "rf_score", "pred_label"
    ]
    fieldnames = base_cols + [c for c in score_cols if c not in base_cols]

    # 4. Initialize classifier once in the main process (we need it for windowing
    #    and to know classifier params; workers will re-init from initializer).
    print("[candidates-to-scored] Initializing classifier...", flush=True)
    from .classifier import HairpinClassifier
    main_clf = HairpinClassifier(
        model_path=args.model,
        species=args.species,
        feature_set=args.feature_set,
        max_hairpin_len=args.max_hairpin_len,
        max_seq_only_len=args.max_seq_only_len,
        window_len=args.window_len,
        step=args.step,
        tier1_min_pairs=args.tier1_min_pairs,
        tier1_min_mfe=args.tier1_min_mfe,
        tier2_enabled=bool(args.tier2),
    )
    print(f"[candidates-to-scored] Classifier initialized (threshold: {main_clf.decision_threshold:.3f}, features: {len(main_clf.feature_cols)})", flush=True)

    # Per-candidate best hairpins (keyed by cand_idx); preserves order for output.
    best_per_cand: Dict[int, Dict] = {}
    scored_count = 0
    rejected_count = 0
    n_pages = (len(metas) + PAGE_SIZE - 1) // PAGE_SIZE
    import time
    t_start = time.time()

    # 5. Run the 4-stage pipeline, page by page.
    print(f"[candidates-to-scored] Processing {len(metas)} candidates in {n_pages} pages of ≤{PAGE_SIZE} (threads={args.threads})", flush=True)

    # Lazy import of run_rnafold_batch (the big win)
    from .parallel import run_rnafold_batch

    with out_path.open("w", encoding="utf-8", newline="") as f_out, \
         rejects_path.open("a", encoding="utf-8", newline="") as f_rej:

        writer = csv.DictWriter(f_out, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        rej_writer = csv.writer(f_rej, delimiter="\t")

        for page_i in range(n_pages):
            page_start = page_i * PAGE_SIZE
            page_end = min(page_start + PAGE_SIZE, len(metas))
            page_metas = metas[page_start:page_end]
            page_t0 = time.time()
            print(f"\n[candidates-to-scored] === Page {page_i+1}/{n_pages}  candidates [{page_start}:{page_end}) ===", flush=True)

            # ---- FAST Stage A: enumerate windows, fold UNIQUE sequences in parallel ----
            # (speed study 2026-12) Identical windows (e.g. every pad70 window is
            # also a pad100 window; overlapping peaks share windows) are folded once,
            # and RNAfold runs as `threads` parallel processes instead of one.
            from .fast_fold import fold_many
            page_order = []  # (local_i, win_start, wseq) in ORIGINAL order: windows first, then shorts
            short_order = []
            for local_i, meta in enumerate(page_metas):
                seq = seqs.get(meta.candidate_id, "")
                seq_norm = seq.upper().replace("T", "U")
                L = len(seq_norm)
                if L == 0:
                    continue
                if L <= main_clf.max_hairpin_len:
                    short_order.append((local_i, 0, seq_norm))
                else:
                    for win_start, wseq in generate_windows(seq_norm, main_clf.window_len, main_clf.step):
                        page_order.append((local_i, win_start, wseq))
            page_order.extend(short_order)
            t_a = time.time()
            fold_cache = fold_many((w for _, _, w in page_order), threads=args.threads,
                                   cache=_FOLD_CACHE, timeout=int(getattr(args, "rnafold_timeout", 3600)))
            n_unique_w = len({w for _, _, w in page_order})
            print(f"  [Stage A] {len(page_order)} windows ({n_unique_w} unique) folded in {time.time()-t_a:.1f}s", flush=True)

            # ---- FAST Stage B: tier1 + find_hairpins, once per unique window ----
            t_b = time.time()
            _WORKER_CLF = main_clf
            hp_by_window: Dict[str, List[Tuple[int, int]]] = {}
            hairpin_jobs = []  # (cand_local_idx, win_start, hp_start, hp_end, wseq, struct, mfe)
            for local_i, win_start, wseq in page_order:
                struct, mfe = fold_cache.get(wseq, ("", 0.0))
                hps = hp_by_window.get(wseq)
                if hps is None:
                    hps = [(a, b) for _, _, a, b in _worker_score_window((0, 0, wseq, struct, mfe))]
                    hp_by_window[wseq] = hps
                for a, b in hps:
                    hairpin_jobs.append((local_i, win_start, a, b, wseq, struct, mfe))
            print(f"  [Stage B] {len(hairpin_jobs)} hairpins in {time.time()-t_b:.1f}s", flush=True)

            # ---- FAST Stage C: features once per unique hairpin, ONE batched RF predict ----
            t_c = time.time()
            uniq_index: Dict[Tuple[str, str, float], int] = {}
            uniq_jobs = []
            job_u = []
            for job in hairpin_jobs:
                _, _, a, b, wseq, struct, mfe = job
                hp_seq = wseq[a:b]
                hp_struct = struct[a:b]
                win_pairs = max(1, struct.count("("))
                hp_pairs = max(0, hp_struct.count("("))
                hp_mfe = mfe * (hp_pairs / win_pairs) if win_pairs > 0 else mfe
                key = (hp_seq, hp_struct, hp_mfe)
                u = uniq_index.get(key)
                if u is None:
                    u = len(uniq_jobs)
                    uniq_index[key] = u
                    uniq_jobs.append(key)
                job_u.append(u)
            feats_rows = _features_parallel(uniq_jobs, main_clf, args.threads)
            if feats_rows:
                X = np.array(feats_rows, dtype=float)
                model = main_clf.model_info.model
                try:
                    model.set_params(n_jobs=max(1, int(args.threads)))
                except Exception:
                    pass
                proba_u = model.predict_proba(X)[:, 1]
            else:
                proba_u = np.zeros(0)
            page_results: List[Dict] = []
            for job, u in zip(hairpin_jobs, job_u):
                local_i, win_start, a, b, wseq, struct, mfe = job
                hp_seq, hp_struct, hp_mfe = uniq_jobs[u]
                if not hp_seq:
                    continue
                proba = float(proba_u[u])
                page_results.append({
                    "cand_idx": local_i, "input_id": f"cand_{local_i}", "mode": "scan",
                    "start": win_start + a, "end": win_start + b, "length": b - a,
                    "rf_score": proba, "pred_label": int(proba >= main_clf.decision_threshold),
                    "mfe": hp_mfe, "dotbracket": hp_struct,
                })
            print(f"  [Stage C] {len(uniq_jobs)} unique hairpins featurised + scored in {time.time()-t_c:.1f}s", flush=True)

            # ---- Stage D: pick best per candidate, write rows in original order ----
            if getattr(args, "best_hairpin", "last") == "max":
                # highest RF score wins (first one on ties) -- what the docs describe
                for r in page_results:
                    cur = best_per_cand.get(r["cand_idx"])
                    if cur is None or r["rf_score"] > cur["rf_score"]:
                        best_per_cand[r["cand_idx"]] = r
            else:
                # legacy behaviour (byte-identical to the original release):
                # the LAST hairpin scanned for a candidate is kept, not the best one.
                for r in page_results:
                    best_per_cand[r["cand_idx"]] = r

            for local_i, meta in enumerate(page_metas):
                row = dict(meta.row)
                if local_i in best_per_cand and best_per_cand[local_i] is not None:
                    best = best_per_cand[local_i]
                    local_s = int(best["start"])
                    local_e = int(best["end"])
                    hp_start0, hp_end0 = _to_genomic_coords(meta, local_s, local_e)
                    hp_len = max(0, hp_end0 - hp_start0)
                    rf = float(best["rf_score"])
                    pred = int(best["pred_label"])
                    row.update({
                        "best_mode": str(best.get("mode", "NA")),
                        "local_hp_start": local_s,
                        "local_hp_end": local_e,
                        "hp_start0": hp_start0,
                        "hp_end0": hp_end0,
                        "hp_len": hp_len,
                        "rf_score": f"{rf:.6f}",
                        "pred_label": str(pred),
                    })
                else:
                    # No hairpin survived — soft reject with NA score
                    rej = _log_reject_direct(None, meta, "NoHairpinFound", "scan returned empty")
                    if not rej.get("sample_id"):
                        rej["sample_id"] = args.sample_id or "NA"
                    rej_writer.writerow([rej.get(col, "") for col in REJECTS_HEADER])
                    rejected_count += 1
                    row.update({
                        "best_mode": "NA",
                        "local_hp_start": "NA",
                        "local_hp_end": "NA",
                        "hp_start0": "NA",
                        "hp_end0": "NA",
                        "hp_len": "NA",
                        "rf_score": "NA",
                        "pred_label": "0",
                    })
                writer.writerow(row)
                scored_count += 1

            # Clear page-local best dict (free memory)
            best_per_cand.clear()
            page_dt = time.time() - page_t0
            page_rate = (page_end - page_start) / max(page_dt, 1e-3) * 60  # cand/min
            elapsed = time.time() - t_start
            done = page_end
            # rate in cand/min = done / (elapsed / 60) = done * 60 / elapsed
            cand_per_min = (done * 60.0) / max(elapsed, 1e-3)
            eta_min = (len(metas) - done) / max(cand_per_min, 1e-3)
            print(f"  [Page {page_i+1}/{n_pages}] {page_dt:.1f}s ({page_rate:,.0f} cand/min). ETA: {eta_min:.0f} min", flush=True)

    # 5. QC
    qc = {
        "stage": "candidates-to-scored",
        "sample_id": args.sample_id or (metas[0].sample_id if metas else "NA"),
        "candidates_total": len(metas),
        "scored_rows_written": scored_count,
        "scored_ok": scored_count - rejected_count,
        "scored_rejected": rejected_count,
        "out_tsv": str(out_path),
        "inputs": {
            "candidates_tsv": str(candidates_tsv),
            "candidates_fa": str(candidates_fa),
            "model": str(args.model),
        },
        "params": {
            "feature_set": args.feature_set,
            "tier2": bool(args.tier2),
            "max_hairpin_len": args.max_hairpin_len,
            "threads": args.threads,
            "page_size": PAGE_SIZE,
        },
    }
    (outdir / "qc_stage2.json").write_text(json.dumps(qc, indent=2), encoding="utf-8")

    print(f"[candidates-to-scored] Done. Scored: {scored_count}. Rejected: {rejected_count}. Total: {time.time()-t_start:.0f}s", flush=True)
    return 0


def build_argparser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="miRPV-NG sRNA-seq: score excised Peak±pad candidates with RF model.")
    p.add_argument("--candidates-tsv", required=True, help="Input candidates.tsv from fastq-to-peaks --genome-fasta")
    p.add_argument("--candidates-fa", required=True, help="Input candidates.fa from fastq-to-peaks --genome-fasta")
    p.add_argument("--model", required=True, help="RF model pickle (.pkl)")
    p.add_argument("--outdir", required=True, help="Output directory")
    p.add_argument("--sample-id", default=None, help="Optional override for sample_id (used only in qc/rejects)")

    p.add_argument("--species", default="hsa")
    p.add_argument("--feature-set", choices=["core36", "extended"], default="extended")
    p.add_argument("--max-hairpin-len", type=int, default=120)
    p.add_argument("--max-seq-only-len", type=int, default=5000)
    p.add_argument("--window-len", type=int, default=100)
    p.add_argument("--step", type=int, default=20)
    p.add_argument("--tier1-min-pairs", type=int, default=18)
    p.add_argument("--tier1-min-mfe", type=float, default=-15.0)
    p.add_argument("--tier2", action="store_true", help="Enable Tier-2 soft-gated features during scoring")
    
    # NEW ARGUMENT
    p.add_argument("--threads", type=int, default=max(1, multiprocessing.cpu_count() - 1), help="Number of parallel threads")

    # FIX-2026-06-15: chunk candidates into pages of N to bound memory (default 50k)
    p.add_argument("--page-size", type=int, default=50000,
                   help="Process candidates in pages of N (default 50000) to bound memory")

    # FIX-2026-06-15: timeout for each RNAfold batch call (default 600s).
    # 5000-cand page with ~9 windows each = 45000 windows. RNAfold needs ~150s
    # for 4500 windows; 45000 windows needs ~1500s, so 600s default risks timeout.
    p.add_argument("--rnafold-timeout", type=int, default=600,
                   help="Per-RNAfold-batch timeout in seconds (default 600). "
                        "Increase to 1800-3600 for large page-sizes.")

    # FIX-2026-06-15: cap windows per RNAfold batch. RNAfold needs ~30ms per
    # 141-nt window; with default 600s timeout, cap is ~18000 windows.
    # When page_size × windows_per_cand > max-windows-per-batch, split the page.
    p.add_argument("--max-windows-per-batch", type=int, default=4000,
                   help="Cap on number of windows sent to a single RNAfold call. "
                        "Pages with more windows are split into sub-batches.")

    p.add_argument("--best-hairpin", choices=["last", "max"], default="last",
                   help="Which scanned hairpin represents a candidate. 'last' reproduces the original "
                        "release exactly (the last hairpin scanned wins); 'max' keeps the highest RF score.")
    return p


def main(argv: Optional[List[str]] = None) -> int:
    ap = build_argparser()
    args = ap.parse_args(argv)
    return run_candidates_to_scored(args)


if __name__ == "__main__":
    raise SystemExit(main())