#!/usr/bin/env python3
"""
Stage 10.5 — Cross-sample hairpin merging.

Reads multiple peaks.known.tsv files (one per sample), merges overlapping
pre-miRNA hairpins across samples, and writes a merged TSV consumed by
Stage 11 (peaks-to-finalists).

Merge signal: two hairpins overlap if the overlap (bp) is >= overlap_frac
(default 0.5 = 50%) of the shorter hairpin's length.

Primary record (best RF score) keeps its metadata; also_seen_in preserves
evidence from merged samples.
"""

from __future__ import annotations

import argparse
import csv
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional


@dataclass
class AlsoSeen:
    sample_id: str
    rf_score: float


@dataclass
class PeakRecord:
    peak_id: str
    sample_id: str
    chrom: str
    strand: str
    peak_center0: int
    best_hp_start0: int
    best_hp_end0: int
    best_rf_score: float
    best_pred_label: int = 0
    known_status: str = "Unknown"
    repeat_class: str = "None"
    raw: Dict[str, str] = field(default_factory=dict)

    @property
    def hp_len(self) -> int:
        return self.best_hp_end0 - self.best_hp_start0


@dataclass
class MergeGroup:
    primary: PeakRecord
    also_seen: List[AlsoSeen]
    is_merged: bool
    n_samples: int
    merged_from: List[str]
    best_rf_score: float
    merged_hp_start0: int
    merged_hp_end0: int


# ---------------------------------------------------------------------------
# Parsing
# ---------------------------------------------------------------------------

def load_peaks(tsv_path: Path) -> List[PeakRecord]:
    """
    Parse a peaks.known.tsv file into PeakRecord objects.

    Hairpin coords: try best_hp_start0/end0 first, fallback to
    best_start0/end0, then leave hp_len=0 (won't merge with anything).
    All raw columns are preserved in the `raw` dict.
    """
    records: List[PeakRecord] = []
    with tsv_path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not reader.fieldnames:
            raise RuntimeError(f"{tsv_path}: empty or headerless TSV")
        for row in reader:
            peak_id = row.get("peak_id", "")
            sample_id = row.get("sample_id", "")

            # Hairpin coords: prefer best_hp_*, fallback to best_*
            hp_start = None
            hp_end = None
            for hs_key, he_key in (
                ("best_hp_start0", "best_hp_end0"),
                ("best_start0", "best_end0"),
            ):
                if hs_key in row and he_key in row:
                    try:
                        hp_start = int(row[hs_key])
                        hp_end = int(row[he_key])
                        if hp_end > hp_start:
                            break
                    except ValueError:
                        pass
                hp_start = None
                hp_end = None

            if hp_start is None or hp_end is None:
                # No valid hairpin coords — mark with zero length
                hp_start = 0
                hp_end = 0

            try:
                rf_score = float(row.get("best_rf_score", "0"))
            except ValueError:
                rf_score = 0.0

            try:
                pred_label = int(row.get("best_pred_label", "0"))
            except ValueError:
                pred_label = 0

            records.append(
                PeakRecord(
                    peak_id=peak_id,
                    sample_id=sample_id,
                    chrom=row.get("chrom", ""),
                    strand=row.get("strand", "+"),
                    peak_center0=int(row.get("peak_center0", "0")),
                    best_hp_start0=hp_start,
                    best_hp_end0=hp_end,
                    best_rf_score=rf_score,
                    best_pred_label=pred_label,
                    known_status=row.get("known_status", "Unknown"),
                    repeat_class=row.get("repeat_class", "None"),
                    raw=dict(row),
                )
            )
    return records


# ---------------------------------------------------------------------------
# Merging
# ---------------------------------------------------------------------------

def _overlap_bp(a0: int, a1: int, b0: int, b1: int) -> int:
    """Return overlapping base pairs between [a0, a1) and [b0, b1)."""
    lo = max(a0, b0)
    hi = min(a1, b1)
    return max(0, hi - lo)


def merge_peaks(peaks: List[PeakRecord], overlap_frac: float = 0.5) -> List[MergeGroup]:
    """
    Group peaks by (chrom, strand); within each group, iteratively merge
    overlapping hairpins.

    Two hairpins overlap when:
      overlap_bp >= overlap_frac * min(hp1_len, hp2_len)
    and both hp_len > 0.

    The best-scoring (highest best_rf_score) unmerged peak becomes the
    primary of each group.
    """
    # Group by chrom + strand
    by_cs: Dict[tuple, List[PeakRecord]] = {}
    for p in peaks:
        key = (p.chrom, p.strand)
        by_cs.setdefault(key, []).append(p)

    groups: List[MergeGroup] = []
    merged_ids: set = set()

    for (chrom, strand), group_peaks in by_cs.items():
        # Sort descending by RF score
        group_peaks.sort(key=lambda x: x.best_rf_score, reverse=True)

        for primary in group_peaks:
            if primary.peak_id in merged_ids:
                continue

            # Find all overlapping unmerged peaks (including primary itself)
            merged_members: List[PeakRecord] = [primary]
            merged_ids.add(primary.peak_id)

            for other in group_peaks:
                if other.peak_id in merged_ids:
                    continue
                if other.hp_len == 0 or primary.hp_len == 0:
                    continue
                ov = _overlap_bp(
                    primary.best_hp_start0, primary.best_hp_end0,
                    other.best_hp_start0, other.best_hp_end0,
                )
                if ov >= overlap_frac * min(primary.hp_len, other.hp_len):
                    merged_members.append(other)
                    merged_ids.add(other.peak_id)

            # Build MergeGroup
            primary_rec = merged_members[0]  # highest RF score
            also_seen = [
                AlsoSeen(p.sample_id, p.best_rf_score)
                for p in merged_members[1:]
            ]

            is_merged = len(merged_members) > 1
            all_starts = [p.best_hp_start0 for p in merged_members]
            all_ends = [p.best_hp_end0 for p in merged_members]

            groups.append(
                MergeGroup(
                    primary=primary_rec,
                    also_seen=also_seen,
                    is_merged=is_merged,
                    n_samples=len(merged_members),
                    merged_from=[p.peak_id for p in merged_members],
                    best_rf_score=primary_rec.best_rf_score,
                    merged_hp_start0=min(all_starts),
                    merged_hp_end0=max(all_ends),
                )
            )

    # Sort output by best_rf_score descending
    groups.sort(key=lambda g: g.best_rf_score, reverse=True)
    return groups


# ---------------------------------------------------------------------------
# Writing
# ---------------------------------------------------------------------------

def write_peaks_merged(out_path: Path, groups: List[MergeGroup]) -> None:
    """
    Write peaks.merged.tsv using all raw columns from the primary record
    plus added merge columns.

    Added columns:
      also_seen_in  — "sample_id:rf_score,..." for merged groups, blank for singletons
      n_samples     — total members in the group
      merged_from    — pipe-separated peak_ids, blank for singletons
      merge_decision — "merged" or "singleton"
    """
    if not groups:
        out_path.write_text("", encoding="utf-8")
        return

    # Build output column list from first group's primary raw
    raw_cols = list(groups[0].primary.raw.keys())

    # Remove raw hp coords (we override with merged ones)
    omit = {"best_hp_start0", "best_hp_end0"}
    base_cols = [c for c in raw_cols if c not in omit]

    add_cols = [
        "also_seen_in",
        "n_samples",
        "merged_from",
        "merge_decision",
        "merged_hp_start0",
        "merged_hp_end0",
    ]
    out_fields = base_cols + add_cols

    with out_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=out_fields, delimiter="\t")
        writer.writeheader()

        for g in groups:
            row = dict(g.primary.raw)

            # Remove raw hp coords (they're replaced by merged ones)
            row.pop("best_hp_start0", None)
            row.pop("best_hp_end0", None)

            # Override hairpin coords with merged span
            row["merged_hp_start0"] = str(g.merged_hp_start0)
            row["merged_hp_end0"] = str(g.merged_hp_end0)

            if g.is_merged:
                row["also_seen_in"] = ",".join(
                    f"{a.sample_id}:{a.rf_score:.6f}" for a in g.also_seen
                )
                row["n_samples"] = str(g.n_samples)
                row["merged_from"] = "|".join(g.merged_from)
                row["merge_decision"] = "merged"
            else:
                row["also_seen_in"] = ""
                row["n_samples"] = "1"
                row["merged_from"] = ""
                row["merge_decision"] = "singleton"

            writer.writerow(row)


# ---------------------------------------------------------------------------
# CLI entry point
# ---------------------------------------------------------------------------

def run_peaks_merge(args: argparse.Namespace) -> int:
    peaks_files: List[Path] = [Path(p) for p in args.peaks_files]
    if len(peaks_files) < 2:
        raise RuntimeError("At least 2 sample peaks files are required for merging.")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    out_merged = outdir / "peaks.merged.tsv"
    out_qc = outdir / "qc_stage10_5.json"

    # Load all peaks
    all_peaks: List[PeakRecord] = []
    for pf in peaks_files:
        all_peaks.extend(load_peaks(pf))

    # Merge
    groups = merge_peaks(all_peaks, overlap_frac=args.overlap_frac)

    # Write output
    write_peaks_merged(out_merged, groups)

    # QC stats
    groups_merged = sum(1 for g in groups if g.is_merged)
    groups_singleton = sum(1 for g in groups if not g.is_merged)
    peaks_merged = sum(g.n_samples for g in groups if g.is_merged)
    peaks_singleton = groups_singleton  # each singleton group = 1 peak

    qc = {
        "peaks_merged": peaks_merged,
        "peaks_singleton": peaks_singleton,
        "groups_merged": groups_merged,
        "groups_singleton": groups_singleton,
        "total_output_records": len(groups),
        "merge_rate": (
            f"{groups_merged}/{len(groups)}"
            if groups else "0/0"
        ),
        "inputs": {
            "peaks_files": [str(p) for p in peaks_files],
        },
        "params": {
            "overlap_frac": args.overlap_frac,
        },
        "outputs": {
            "peaks_merged_tsv": str(out_merged),
        },
    }
    out_qc.write_text(json.dumps(qc, indent=2), encoding="utf-8")

    print(f"[peaks-merge] peaks.merged.tsv: {out_merged}")
    print(f"[peaks-merge] qc:               {out_qc}")
    return 0


def build_argparser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        description="Stage 10.5: cross-sample hairpin merging."
    )
    ap.add_argument(
        "--peaks-files",
        nargs="+",
        required=True,
        help="Two or more peaks.known.tsv files (one per sample).",
    )
    ap.add_argument(
        "--outdir",
        required=True,
        help="Output directory.",
    )
    ap.add_argument(
        "--overlap-frac",
        type=float,
        default=0.5,
        help="Fraction of shorter hairpin length required for overlap merge (default: 0.5 = 50%).",
    )
    return ap


def main(argv: Optional[List[str]] = None) -> int:
    args = build_argparser().parse_args(argv)
    return run_peaks_merge(args)


if __name__ == "__main__":
    raise SystemExit(main())