#!/usr/bin/env python3
"""
sRNA-seq Stage 12 — Strict finalists -> structures (RNAfold) + FASTA

Inputs:
  - strict_finalists.tsv (Stage 11 output)
  - candidates.fa        (from fastq-to-peaks excision; contains pad70/pad100 sequences)

Outputs (strict finalists only):
  - candidates_struct.tsv
  - candidates_struct.fa
  - rejects.tsv
  - qc_stage12.json

Key logic:
  - For each finalist peak row, choose candidate fasta id = peak_id + "|pad{best_pad}"
  - Fetch that exact sequence from candidates.fa
  - Run RNAfold to obtain dot-bracket + MFE
  - Write compact struct TSV + FASTA

Multithreading:
  - FIX-1 (June 2026): uses `run_rnafold_parallel` from mirpv_ng.parallel,
    which feeds chunksize=50 sequences to each RNAfold subprocess,
    amortizing per-invocation startup. The previous ProcessPoolExecutor-
    per-sequence pattern paid RNAfold startup cost (~50-200ms) once per
    sequence and was the dominant component of the ~6h Stage 12 runtime.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import subprocess
from concurrent.futures import as_completed
from pathlib import Path
from typing import Dict, List, Optional, Tuple

# FIX-1: Use the unified batched RNAfold runner from mirpv_ng.parallel
# (one RNAfold process per worker, N=chunksize sequences per process).
# This replaces the previous "one sequence per worker" pattern that paid
# RNAfold startup cost (~50-200ms) once per sequence.
from .parallel import ParallelConfig, run_rnafold_parallel


STAGE = "STRUCT"


def ensure_rejects_header(path: Path) -> None:
    if path.exists():
        return
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["sample_id", "stage", "chrom", "start", "end", "strand", "item_id", "status", "reason", "details"])


def append_reject(
    path: Path,
    sample_id: str,
    chrom: str,
    start: int,
    end: int,
    strand: str,
    item_id: str,
    status: str,
    reason: str,
    details: str,
) -> None:
    with path.open("a", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow([sample_id, STAGE, chrom, start, end, strand, item_id, status, reason, details])


def load_fasta_to_dict(path: Path) -> Dict[str, str]:
    """Load FASTA into dict id->seq (expects unique IDs)."""
    seqs: Dict[str, List[str]] = {}
    cur_id: Optional[str] = None
    with path.open("r", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                cur_id = line[1:].strip()
                if cur_id not in seqs:
                    seqs[cur_id] = []
                continue
            if cur_id is None:
                continue
            seqs[cur_id].append(line.strip())
    return {k: "".join(v).upper().replace("T", "U") for k, v in seqs.items()}


def parse_rnafold_output(stdout: str) -> Tuple[str, float]:
    """
    Returns (dotbracket, mfe).
    RNAfold typical output for fasta on stdin:
      >id
      SEQUENCE
      ....(((...))).... (-23.40)
    """
    lines = [x.strip() for x in stdout.splitlines() if x.strip()]
    if not lines:
        raise ValueError("RNAfold produced empty output")

    # last non-empty line should contain structure + mfe in parentheses
    last = lines[-1]
    m = re.search(r"^([().\[\]{}<>A-Za-z]+)\s+\(([-0-9.]+)\)", last)
    if not m:
        # Some versions format differently; try to pull mfe anywhere
        m2 = re.search(r"([().]+).*\(([-0-9.]+)\)", last)
        if not m2:
            raise ValueError(f"Could not parse RNAfold line: {last}")
        return m2.group(1), float(m2.group(2))

    dot = m.group(1)
    mfe = float(m.group(2))
    return dot, mfe


# NOTE: The previous per-sequence worker `rnafold_one` was removed in
# FIX-1. We now use `run_rnafold_parallel` from `mirpv_ng.parallel` which
# batches chunksize=50 sequences per RNAfold subprocess. The old function
# paid RNAfold startup cost (~50-200ms) once per sequence; the new
# function pays it once per 50 sequences (~50x amortization).


_GENOME_CACHE = {}


def _fetch_hairpin(genome_fasta, row):
    """Hairpin sequence (5'->3' on the peak strand) from best_hp_start0/best_hp_end0; "" if unavailable."""
    try:
        import pysam
        hs, he = int(row["best_hp_start0"]), int(row["best_hp_end0"])
        if he <= hs:
            return ""
        G = _GENOME_CACHE.get(genome_fasta) or _GENOME_CACHE.setdefault(genome_fasta, pysam.FastaFile(genome_fasta))
        seq = G.fetch(row["chrom"], hs, he).upper()
    except Exception:
        return ""
    if row.get("strand") == "-":
        seq = seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
    return seq


def run_finalists_to_struct(args: argparse.Namespace) -> int:
    strict_tsv = Path(args.strict_finalists_tsv)
    candidates_fa = Path(args.candidates_fa)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    out_tsv = outdir / "candidates_struct.tsv"
    out_fa = outdir / "candidates_struct.fa"
    out_rejects = outdir / "rejects.tsv"
    out_qc = outdir / "qc_stage12.json"
    ensure_rejects_header(out_rejects)

    fasta_map = load_fasta_to_dict(candidates_fa)

    # Read strict finalists
    with strict_tsv.open("r", encoding="utf-8", newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        if not r.fieldnames:
            raise RuntimeError("strict_finalists.tsv has no header")

        needed = {"peak_id", "chrom", "strand", "best_pad", "final_label"}
        miss = [c for c in needed if c not in r.fieldnames]
        if miss:
            raise RuntimeError(f"strict_finalists.tsv missing required columns: {miss}")

        # We only fold strict labels (but strict file should already contain only them)
        strict_labels = {"Known-Confirmed", "Known-Atypical", "Novel-High"}

        jobs: List[Tuple[str, str, Dict[str, str]]] = []
        n_in = 0
        n_skip = 0

        for row in r:
            n_in += 1
            final_label = (row.get("final_label") or "").strip()
            if final_label not in strict_labels:
                n_skip += 1
                continue

            peak_id = row["peak_id"]
            pad = row.get("best_pad", "70")
            seq_id = f"{peak_id}|pad{pad}"

            seq = fasta_map.get(seq_id)
            if not seq:
                # Attempt small recovery: sometimes IDs differ by whitespace
                seq = fasta_map.get(seq_id.strip())
            if not seq and getattr(args, "genome_fasta", None):
                # Early-confirmed known peaks (best_pad=NA) never went through candidates-filter, so
                # they have no padded candidate sequence. Fetch the hairpin region from the genome.
                seq = _fetch_hairpin(args.genome_fasta, row)
            if not seq:
                append_reject(
                    out_rejects,
                    sample_id=row.get("sample_id", args.sample_id or "NA"),
                    chrom=row.get("chrom", "NA"),
                    start=int(row.get("best_hp_start0", "0") or 0),
                    end=int(row.get("best_hp_end0", "0") or 0),
                    strand=row.get("strand", "."),
                    item_id=peak_id,
                    status="Reject",
                    reason="MissingCandidateSequence",
                    details=f"expected_fasta_id={seq_id}",
                )
                continue

            jobs.append((seq_id, seq, row))

    # Run RNAfold in parallel
    # FIX-1: Use the batched runner from mirpv_ng.parallel. Each worker
    # process folds `chunksize` sequences in a single RNAfold invocation,
    # amortizing per-invocation startup (typically 50-200ms).
    results: List[Tuple[str, str, str, float, Dict[str, str]]] = []
    n_ok = 0
    n_fail = 0

    if jobs:
        seq_ids = [j[0] for j in jobs]
        seqs = [j[1] for j in jobs]
        rows = [j[2] for j in jobs]

        # Default chunksize=50 is a good trade-off between memory and
        # process-startup amortization. Tunable via MIRPV_CHUNKSIZE env.
        pcfg = ParallelConfig(
            jobs=max(1, int(args.threads)),
            backend="process",
            chunksize=int(getattr(args, "chunksize", 50) or 50),
            tmpdir=None,
        )
        try:
            # speed study fix: the original run_rnafold_parallel() hands a nested
            # function to a process pool, which cannot be pickled, so EVERY fold
            # failed whenever --threads > 1. Use the thread-based fold_many().
            from .fast_fold import fold_many
            _cache = fold_many(seqs, threads=max(1, int(args.threads)), rnafold_bin=args.rnafold)
            fold_results = [_cache[s_.upper().replace("T", "U")] for s_ in seqs]
        except Exception as e:
            # If the runner itself errors out (e.g. RNAfold missing), log
            # one reject per job and continue.
            fold_results = [("", 0.0)] * len(seqs)
            print(f"[finalists-to-struct] RNAfold batch failed: {e}", file=__import__("sys").stderr)

        # FIX-19: open rejects once and reuse the writer for both
        # missing-id and failed-fold rows. Keep results ordered by
        # submission order (deterministic output for regression diffs).
        with out_rejects.open("a", encoding="utf-8", newline="") as rej_f:
            rej_w = csv.writer(rej_f, delimiter="\t")
            for i, (seq_id, seq, row) in enumerate(jobs):
                struct, mfe = fold_results[i] if i < len(fold_results) else ("", 0.0)
                # Treat empty (struct, mfe) as failure (timeout / parse error)
                if not struct:
                    n_fail += 1
                    rej_w.writerow([
                        row.get("sample_id", args.sample_id or "NA"),
                        STAGE,
                        row.get("chrom", "NA"),
                        int(row.get("best_hp_start0", "0") or 0),
                        int(row.get("best_hp_end0", "0") or 0),
                        row.get("strand", "."),
                        row.get("peak_id", "NA"),
                        "Reject",
                        "RNAfoldFailed",
                        "empty struct/mfe from batch runner (timeout or parse error)",
                    ])
                else:
                    results.append((seq_id, seq, struct, mfe, row))
                    n_ok += 1

    # Write outputs
    struct_fields = [
        "candidate_id",
        "peak_id",
        "sample_id",
        "chrom",
        "strand",
        "peak_center0",
        "pad",
        "final_label",
        "known_status",
        "known_db",
        "known_id",
        "best_rf_score",
        "best_pred_label",
        "best_hp_start0",
        "best_hp_end0",
        "best_hp_len",
        "seq_len",
        "mfe",
        "dotbracket",
        "seq",
    ]

    with out_tsv.open("w", encoding="utf-8", newline="") as fo, out_fa.open("w", encoding="utf-8") as ff:
        w = csv.DictWriter(fo, fieldnames=struct_fields, delimiter="\t")
        w.writeheader()

        for seq_id, seq, dot, mfe, row in results:
            peak_id = row.get("peak_id", "NA")
            sample_id = row.get("sample_id", args.sample_id or "NA")
            chrom = row.get("chrom", "NA")
            strand = row.get("strand", ".")
            peak_center0 = row.get("peak_center0", row.get("peak_center", "NA"))
            pad = row.get("best_pad", "NA")

            w.writerow({
                "candidate_id": seq_id,
                "peak_id": peak_id,
                "sample_id": sample_id,
                "chrom": chrom,
                "strand": strand,
                "peak_center0": peak_center0,
                "pad": pad,
                "final_label": row.get("final_label", "NA"),
                "known_status": row.get("known_status", "NA"),
                "known_db": row.get("known_db", "NA"),
                "known_id": row.get("known_id", "NA"),
                "best_rf_score": row.get("best_rf_score", "NA"),
                "best_pred_label": row.get("best_pred_label", "NA"),
                "best_hp_start0": row.get("best_hp_start0", "NA"),
                "best_hp_end0": row.get("best_hp_end0", "NA"),
                "best_hp_len": row.get("best_hp_len", "NA"),
                "seq_len": str(len(seq)),
                "mfe": f"{mfe:.3f}",
                "dotbracket": dot,
                "seq": seq,
            })

            ff.write(f">{seq_id}\n{seq}\n")

    qc = {
        "sample_id": args.sample_id or "NA",
        "strict_in": len(jobs),
        "fold_ok": n_ok,
        "fold_failed": n_fail,
        "skipped_non_strict_rows": n_skip,
        "inputs": {
            "strict_finalists_tsv": str(strict_tsv),
            "candidates_fa": str(candidates_fa),
        },
        "params": {
            "rnafold": args.rnafold,
            "threads": int(args.threads),
        },
        "outputs": {
            "candidates_struct_tsv": str(out_tsv),
            "candidates_struct_fa": str(out_fa),
            "rejects_tsv": str(out_rejects),
        },
    }
    out_qc.write_text(json.dumps(qc, indent=2), encoding="utf-8")

    print(f"[finalists-to-struct] candidates_struct.tsv: {out_tsv}")
    print(f"[finalists-to-struct] candidates_struct.fa:  {out_fa}")
    print(f"[finalists-to-struct] rejects.tsv:          {out_rejects}")
    print(f"[finalists-to-struct] qc:                   {out_qc}")
    return 0


def build_argparser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description="Stage 12: strict finalists -> RNAfold structures (only strict).")
    ap.add_argument("--strict-finalists-tsv", required=True)
    ap.add_argument("--candidates-fa", required=True, help="FASTA from fastq-to-peaks excision (pad sequences).")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--sample-id", default=None)
    ap.add_argument("--rnafold", default="RNAfold")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument(
        "--chunksize",
        type=int,
        default=50,
        help="Sequences per RNAfold process (default 50). Larger = fewer "
             "process startups but more memory per worker. Set via env "
             "MIRPV_CHUNKSIZE to override globally.",
    )
    return ap


def main(argv: Optional[List[str]] = None) -> int:
    args = build_argparser().parse_args(argv)
    return run_finalists_to_struct(args)


if __name__ == "__main__":
    raise SystemExit(main())
