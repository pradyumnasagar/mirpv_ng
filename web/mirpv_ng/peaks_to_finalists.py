#!/usr/bin/env python3
"""
sRNA-seq Stage 11 — Peaks -> Finalists (decision ladder output).

Inputs:
  - peaks.scored.tsv   (Stage 9.5 output, one row per peak with best_* fields)
  - peaks.known.tsv    (Stage 10 output, one row per peak with known_status etc.)

Outputs:
  - candidates.tsv         (ALL peaks, compact: metadata + best scores + known + final_decision)
  - strict_finalists.tsv   (ONLY strict finalists: Known-Confirmed, Known-Atypical, Novel-High)
  - rejects.tsv            (auditable, every non-strict peak gets a reason)
  - qc_stage11.json

Notes:
  - This stage does NOT fold RNA. It only labels and selects.
  - Structure generation remains separate (Stage 12), to obey your two-layer output rule.
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Dict, List, Optional, Tuple


STAGE = "FINAL_SELECT"


def _as_int(x: str, default: int = 0) -> int:
    try:
        return int(x)
    except Exception:
        return default


def _as_float(x: str, default: float = 0.0) -> float:
    try:
        return float(x)
    except Exception:
        return default


def write_rejects_header(path: Path) -> None:
    # Always overwrite on each run (prevents stale reasons from older runs)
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


def read_tsv_as_dict(path: Path, key_col: str) -> Dict[str, Dict[str, str]]:
    out: Dict[str, Dict[str, str]] = {}
    with path.open("r", encoding="utf-8", newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        if not r.fieldnames:
            raise RuntimeError(f"{path} has no header")
        if key_col not in r.fieldnames:
            raise RuntimeError(f"{path} missing key column: {key_col}")
        for row in r:
            k = row.get(key_col)
            if not k:
                continue
            out[k] = row
    return out



def _norm_repeat_class(x: str) -> str:
    if x is None:
        return ""
    x = str(x).strip()
    if not x or x.upper() in {"NA", "NONE", "NO", "NAN"}:
        return ""
    # RepeatMasker sometimes gives things like "LTR/ERV1" or "SINE/Alu"
    x = x.split("/")[0].strip().upper()
    return x




def decision_ladder(
    known_status: str,
    best_rf_score: float,
    best_pred_label: int,
    repeat_class: str,
    args: argparse.Namespace,
) -> Tuple[str, str]:
    """
    Returns (final_label, reason).

    final_label:
      - Known-Confirmed
      - Known-Atypical
      - Novel-High
      - Reject
    """
    rc = _norm_repeat_class(repeat_class)

    block = set(_norm_repeat_class(x) for x in (args.repeat_block or []))
    allow = set(_norm_repeat_class(x) for x in (args.repeat_allow or []))

    # 1) Allow overrides everything
    if allow and rc in allow:
        pass  # do not block even if it appears in block

    # 2) If allowlist is provided and rc not in it -> reject
    elif allow and rc not in allow:
        return ("Reject", f"RepeatNotAllowed:{rc}")

    # 3) Otherwise apply blocklist
    elif rc in block:
        return ("Reject", f"RepeatBlocked:{rc}")

    # Choose RF thresholds depending on repeat status
    if rc and rc != "None":
        rf_min_known_atyp = args.known_atyp_min_rf_repeat
        rf_min_novel = args.novel_high_min_rf_repeat
    else:
        rf_min_known_atyp = args.known_atyp_min_rf
        rf_min_novel = args.novel_high_min_rf


    ks = (known_status or "Unknown").strip()

    # Known confirmed always strict (it already had mature-first overlap)
    if ks == "Known-Confirmed":
        return "Known-Confirmed", "KnownConfirmed"

    # Known atypical: require RF support to avoid noise inside known loci
    if ks == "Known-Atypical":
        if best_rf_score >= rf_min_known_atyp:
            return "Known-Atypical", "KnownAtypical+RF"
        return "Reject", f"KnownAtypicalLowRF<{rf_min_known_atyp:.3f}"

    # Unknown: require model label + high score
    if ks == "Unknown":
        if best_pred_label == 1 and best_rf_score >= rf_min_novel:
            return "Novel-High", "Unknown+RFHigh"
        # Keep it explicitly rejected (auditable)
        if best_pred_label != 1:
            return "Reject", "UnknownPredLabel0"
        return "Reject", f"UnknownLowRF<{rf_min_novel:.3f}"

    # Anything else is treated conservatively
    return "Reject", f"UnhandledKnownStatus:{ks}"



# ---------------------------------------------------------------------------
# Read evidence (branch read-evidence; rules fixed in docs/READ_EVIDENCE_RULES.md)
# ---------------------------------------------------------------------------
class ReadIndex:
    """Placed reads (from fastq-to-peaks --placed-reads-out), indexed per chrom/strand."""

    def __init__(self, path: str):
        import gzip
        import numpy as np
        tmp: Dict[Tuple[str, str], List[Tuple[int, int]]] = {}
        with gzip.open(path, "rt") as f:
            next(f)
            for ln in f:
                c, a, b, st = ln.rstrip("\n").split("\t")
                tmp.setdefault((c, st), []).append((int(a), int(b)))
        self.idx = {}
        for k, v in tmp.items():
            arr = np.array(sorted(v), dtype=np.int64)
            self.idx[k] = (arr[:, 0], arr[:, 1])

    def reads_in(self, chrom: str, strand: str, s: int, e: int, slack: int = 2):
        import numpy as np
        if (chrom, strand) not in self.idx:
            return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)
        st, en = self.idx[(chrom, strand)]
        lo = np.searchsorted(st, s - slack, "left")
        hi = np.searchsorted(st, e + slack, "right")
        a, b = st[lo:hi], en[lo:hi]
        keep = b <= e + slack
        return a[keep], b[keep]


def read_evidence(ri: "ReadIndex", chrom: str, strand: str, hs: int, he: int) -> Dict[str, float]:
    import numpy as np
    a, b = ri.reads_in(chrom, strand, hs, he)
    n = len(a)
    out = {"re_n": n, "re_frac_20_24": 0.0, "re_prec5p": 0.0, "re_arm5": 0, "re_arm3": 0}
    if n == 0:
        return out
    L = b - a
    out["re_frac_20_24"] = float(((L >= 20) & (L <= 24)).mean())
    mid = (hs + he) / 2.0
    left = (a + b) / 2.0 < mid
    n_left, n_right = int(left.sum()), int((~left).sum())
    # 5' arm is the genomic-left arm on '+', genomic-right on '-'
    out["re_arm5"], out["re_arm3"] = (n_left, n_right) if strand == "+" else (n_right, n_left)
    dom = left if n_left >= n_right else ~left
    five = a[dom] if strand == "+" else b[dom]
    if len(five):
        vals, cnt = np.unique(five, return_counts=True)
        mode = vals[np.argmax(cnt)]
        out["re_prec5p"] = float((np.abs(five - mode) <= 1).mean())
    return out


def read_evidence_decision(ev, rf, pred, repeat_class, args) -> Tuple[Optional[str], str]:
    hard_block = {"SATELLITE", "SIMPLE_REPEAT", "LOW_COMPLEXITY"}
    rc = (repeat_class or "None").upper()
    if rc in hard_block:
        return None, ""  # leave to the original ladder (blocked)
    dicer = (ev["re_n"] >= args.re_min_reads and ev["re_frac_20_24"] >= args.re_min_frac_20_24
             and ev["re_prec5p"] >= args.re_min_prec5p)
    two_arm = ev["re_arm5"] >= args.re_min_arm_reads and ev["re_arm3"] >= args.re_min_arm_reads
    is_repeat = rc not in {"NONE", "", "NA"}
    tag = f"n={ev['re_n']};f2024={ev['re_frac_20_24']:.2f};p5={ev['re_prec5p']:.2f};arms={ev['re_arm5']}/{ev['re_arm3']}"
    if not dicer:
        return "Reject", f"NoDicerReadEvidence({tag})"
    if not is_repeat and pred == 1 and rf >= args.novel_high_min_rf:
        return "Novel-High", f"Unknown+RFHigh+DicerReads({tag})"
    if two_arm and rf >= args.re_min_rf:
        return "Novel-High", f"Unknown+RF>={args.re_min_rf}+TwoArmDicerReads({tag})"
    return "Reject", f"ReadEvidenceInsufficient(rf={rf:.3f};{tag})"

def run_peaks_to_finalists(args: argparse.Namespace) -> int:
    peaks_scored = Path(args.peaks_scored_tsv)
    peaks_known = Path(args.peaks_known_tsv)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    out_candidates = outdir / "candidates.tsv"
    out_strict = outdir / "strict_finalists.tsv"
    out_rejects = outdir / "rejects.tsv"
    out_qc = outdir / "qc_stage11.json"

    write_rejects_header(out_rejects)


    known_by_peak = read_tsv_as_dict(peaks_known, key_col="peak_id")
    ri = ReadIndex(args.read_evidence_reads) if getattr(args, "read_evidence_reads", None) else None

    with peaks_scored.open("r", encoding="utf-8", newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        if not r.fieldnames:
            raise RuntimeError("peaks.scored.tsv has no header")

        required = {"peak_id", "sample_id", "chrom", "strand", "peak_center0", "best_pad", "best_rf_score", "best_pred_label"}
        miss = [c for c in required if c not in r.fieldnames]
        if miss:
            raise RuntimeError(f"peaks.scored.tsv missing required columns: {miss}")

        # Compact schema for candidates.tsv
        cand_fields = [
            "peak_id",
            "sample_id",
            "chrom",
            "strand",
            "peak_center0",
            "island_id",
            "anchor_type",
            "repeat_class",
            "depth_raw",
            "cpm",
            "len_mode",
            "frac_20_24",
            "dominance",
            "prec5p",
            "start_entropy",
            "best_pad",
            "best_rf_score",
            "best_pred_label",
            "best_hp_start0",
            "best_hp_end0",
            "best_hp_len",
            "known_status",
            "known_basis",
            "known_db",
            "known_id",
            "known_feature",
            "final_label",
            "final_reason",
        ]

        strict_fields = cand_fields  # same columns, but subset rows

        n_total = 0
        n_strict = 0
        counts = {"Known-Confirmed": 0, "Known-Atypical": 0, "Novel-High": 0, "Reject": 0}

        with out_candidates.open("w", encoding="utf-8", newline="") as fo, out_strict.open("w", encoding="utf-8", newline="") as fs:
            wc = csv.DictWriter(fo, fieldnames=cand_fields, delimiter="\t")
            ws = csv.DictWriter(fs, fieldnames=strict_fields, delimiter="\t")
            wc.writeheader()
            ws.writeheader()

            for row in r:
                n_total += 1
                peak_id = row["peak_id"]
                sample_id = row.get("sample_id") or (args.sample_id or "NA")
                chrom = row["chrom"]
                strand = row["strand"] if row["strand"] in {"+", "-"} else "."
                peak_center0 = _as_int(row.get("peak_center0", "0"))

                # Merge known fields (if missing, treat as Unknown)
                krow = known_by_peak.get(peak_id, {})
                known_status = krow.get("known_status", "Unknown")
                known_basis = krow.get("known_basis", "none")
                known_db = krow.get("known_db", "NA")
                known_id = krow.get("known_id", "NA")
                known_feature = krow.get("known_feature", "NA")

                best_rf = _as_float(row.get("best_rf_score", "0"))
                best_pred = _as_int(row.get("best_pred_label", "0"))
                repeat_class = _norm_repeat_class(row.get("repeat_class", "")) or "None"

                final_label = None
                if ri is not None and (known_status or "Unknown").strip() == "Unknown":
                    hs = _as_int(row.get("best_hp_start0", "NA"), -1)
                    he = _as_int(row.get("best_hp_end0", "NA"), -1)
                    if hs >= 0 and he > hs:
                        ev = read_evidence(ri, chrom, strand, hs, he)
                        final_label, final_reason = read_evidence_decision(
                            ev, best_rf, best_pred, repeat_class, args)
                if final_label is None:
                  final_label, final_reason = decision_ladder(
                      known_status=known_status,
                      best_rf_score=best_rf,
                      best_pred_label=best_pred,
                      repeat_class=repeat_class,
                      args=args,
                  )
                counts[final_label] = counts.get(final_label, 0) + 1

                out_row = {
                    "peak_id": peak_id,
                    "sample_id": sample_id,
                    "chrom": chrom,
                    "strand": strand,
                    "peak_center0": row.get("peak_center0", "NA"),
                    "island_id": row.get("island_id", "NA"),
                    "anchor_type": row.get("anchor_type", "NA"),
                    "repeat_class": repeat_class or "None",
                    "depth_raw": row.get("depth_raw", "NA"),
                    "cpm": row.get("cpm", "NA"),
                    "len_mode": row.get("len_mode", "NA"),
                    "frac_20_24": row.get("frac_20_24", "NA"),
                    "dominance": row.get("dominance", "NA"),
                    "prec5p": row.get("prec5p", "NA"),
                    "start_entropy": row.get("start_entropy", "NA"),
                    "best_pad": row.get("best_pad", "NA"),
                    "best_rf_score": f"{best_rf:.6f}",
                    "best_pred_label": str(best_pred),
                    "best_hp_start0": row.get("best_hp_start0", "NA"),
                    "best_hp_end0": row.get("best_hp_end0", "NA"),
                    "best_hp_len": row.get("best_hp_len", "NA"),
                    "known_status": known_status,
                    "known_basis": known_basis,
                    "known_db": known_db,
                    "known_id": known_id,
                    "known_feature": known_feature,
                    "final_label": final_label,
                    "final_reason": final_reason,
                }

                wc.writerow(out_row)

                if final_label in {"Known-Confirmed", "Known-Atypical", "Novel-High"}:
                    ws.writerow(out_row)
                    n_strict += 1
                else:
                    # Log rejects (auditable)
                    q0 = _as_int(row.get("best_start0", row.get("best_hp_start0", "0")), 0)
                    q1 = _as_int(row.get("best_end0", row.get("best_hp_end0", "0")), 0)
                    append_reject(
                        out_rejects,
                        sample_id=sample_id,
                        chrom=chrom,
                        start=q0,
                        end=q1,
                        strand=strand,
                        item_id=peak_id,
                        status="Reject",
                        reason=final_reason,
                        details=f"known={known_status};rf={best_rf:.3f};pred={best_pred};repeat={repeat_class}",
                    )

            # speed-study fix: Known-Confirmed peaks skipped by candidates-filter never reach
            # peaks.scored.tsv, so the loop above never sees them. Add them back on request.
            if getattr(args, "include_unscored_known", False):
                seen = set()
                with peaks_scored.open("r", encoding="utf-8", newline="") as f2:
                    for rr in csv.DictReader(f2, delimiter="\t"):
                        seen.add(rr["peak_id"])
                for pid, krow in known_by_peak.items():
                    if pid in seen or krow.get("known_status") != "Known-Confirmed":
                        continue
                    out_row = {k: krow.get(k, "NA") for k in cand_fields}
                    out_row.update({"peak_id": pid, "best_pad": "NA", "best_rf_score": "NA", "best_pred_label": "NA",
                                    "best_hp_start0": krow.get("precursor_start0", "NA"),
                                    "best_hp_end0": krow.get("precursor_end0", "NA"), "best_hp_len": "NA",
                                    "final_label": "Known-Confirmed", "final_reason": "KnownConfirmed(unscored)"})
                    wc.writerow(out_row); ws.writerow(out_row)
                    n_total += 1; n_strict += 1; counts["Known-Confirmed"] += 1

        qc = {
            "sample_id": args.sample_id or "NA",
            "peaks_total": n_total,
            "strict_finalists": n_strict,
            "counts": counts,
            "inputs": {
                "peaks_scored_tsv": str(peaks_scored),
                "peaks_known_tsv": str(peaks_known),
            },
            "params": {
                "known_atyp_min_rf": args.known_atyp_min_rf,
                "novel_high_min_rf": args.novel_high_min_rf,
                "known_atyp_min_rf_repeat": args.known_atyp_min_rf_repeat,
                "novel_high_min_rf_repeat": args.novel_high_min_rf_repeat,
                "repeat_block": list(args.repeat_block),
                "repeat_allow": list(args.repeat_allow),
            },
            "outputs": {
                "candidates_tsv": str(out_candidates),
                "strict_finalists_tsv": str(out_strict),
                "rejects_tsv": str(out_rejects),
            },
        }
        out_qc.write_text(json.dumps(qc, indent=2), encoding="utf-8")

    print(f"[peaks-to-finalists] candidates.tsv:       {out_candidates}")
    print(f"[peaks-to-finalists] strict_finalists.tsv: {out_strict}")
    print(f"[peaks-to-finalists] rejects.tsv:          {out_rejects}")
    print(f"[peaks-to-finalists] qc:                   {out_qc}")
    return 0


def build_argparser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description="Stage 11: merge scored peaks + known labels and select strict finalists.")
    ap.add_argument("--peaks-scored-tsv", required=True)
    ap.add_argument("--peaks-known-tsv", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--sample-id", default=None)

    # Decision thresholds (defaults are conservative; tweak later without code edits)
    ap.add_argument("--known-atyp-min-rf", type=float, default=0.55)
    ap.add_argument("--novel-high-min-rf", type=float, default=0.65)

    # If repeat_class is not None, require stricter thresholds by default
    ap.add_argument("--known-atyp-min-rf-repeat", type=float, default=0.65)
    ap.add_argument("--novel-high-min-rf-repeat", type=float, default=0.75)

    # Repeat handling
    ap.add_argument("--repeat-block", nargs="*", default=["Satellite", "Simple_repeat", "Low_complexity"])
    ap.add_argument("--repeat-allow", nargs="*", default=[],
                    help="If provided, only these repeat classes are allowed; others are rejected.")

    ap.add_argument("--read-evidence-reads", default=None,
                    help="placed reads .tsv.gz from fastq-to-peaks --placed-reads-out; enables read-evidence calls")
    ap.add_argument("--re-min-rf", type=float, default=0.30)
    ap.add_argument("--re-min-reads", type=int, default=5)
    ap.add_argument("--re-min-frac-20-24", type=float, default=0.6)
    ap.add_argument("--re-min-prec5p", type=float, default=0.5)
    ap.add_argument("--re-min-arm-reads", type=int, default=1)
    return ap


def main(argv: Optional[List[str]] = None) -> int:
    args = build_argparser().parse_args(argv)
    return run_peaks_to_finalists(args)


if __name__ == "__main__":
    raise SystemExit(main())
