"""Stage 13.5: Confirm mature miRNA predictions with BAM read evidence."""
import argparse
import csv
import json
import logging
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Optional

import pysam

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Data structures
# ---------------------------------------------------------------------------


@dataclass
class CandidateRecord:
    miRNA_name: str
    chrom: str
    mature_start: int
    mature_end: int
    mature_strand: str
    sample_id: str = ""


@dataclass
class ReadRecord:
    query_name: str
    start: int  # aligned start (0-based)
    end: int  # aligned end (0-based)
    length: int  # insert length
    seq: str  # read sequence
    cigar: str = ""


@dataclass
class ConfirmationResult:
    candidate: CandidateRecord
    sample_id: str
    conf_score: float
    category: str  # CONFIRMED / WEAK / UNSUPPORTED
    depth_score: float
    entropy_score: float
    length_score: float
    read_count: int
    frac_21_24nt: float
    n_blocked: int = 0
    png_file: str = ""
    bam_path: str = ""
    reads: List[ReadRecord] = field(default_factory=list)


# ---------------------------------------------------------------------------
# Utility: Shannon entropy
# ---------------------------------------------------------------------------


def shannon_entropy(fractions: List[float]) -> float:
    """Normalized Shannon entropy of a probability distribution.
    Returns 1.0 for uniform, approaches 0 for concentrated.
    """
    nonzero = [p for p in fractions if p > 0]
    if not nonzero:
        return 0.0
    raw = -sum(p * math.log2(p) for p in nonzero)
    max_entropy = math.log2(len(fractions)) if len(fractions) > 1 else 1.0
    return raw / max_entropy if max_entropy > 0 else 0.0


# ---------------------------------------------------------------------------
# BamReader
# ---------------------------------------------------------------------------


class BamReader:
    """Wraps pysam for reading aligned reads, with optional blocklist exclusion."""

    def __init__(
        self,
        bam_path: str,
        genome_path: str,
        blocklist_bam: Optional[str] = None,
    ):
        self.bam_path = bam_path
        self._bam = pysam.AlignmentFile(bam_path, "rb")
        self._blocklist: set = set()
        if blocklist_bam:
            try:
                with pysam.AlignmentFile(blocklist_bam, "rb") as bl:
                    for read in bl.fetch():
                        self._blocklist.add(read.query_name)
                logger.info(f"Loaded {len(self._blocklist)} blocklist reads from {blocklist_bam}")
            except Exception as exc:
                logger.warning(f"Could not load blocklist {blocklist_bam}: {exc}; continuing without it")

    def fetch_region(
        self, chrom: str, start: int, end: int
    ) -> List[ReadRecord]:
        """Fetch all reads overlapping [start, end] (0-based, half-open).
        Excludes any reads whose query_name is in blocklist.
        """
        reads = []
        try:
            for read in self._bam.fetch(chrom, start, end):
                if read.query_name in self._blocklist:
                    continue
                if read.is_unmapped:
                    continue
                r_start = read.reference_start
                r_end = read.reference_end
                r_len = abs(read.template_length)
                seq = read.query_sequence or ""
                cigar = read.cigarstring or ""
                reads.append(
                    ReadRecord(
                        query_name=read.query_name,
                        start=r_start,
                        end=r_end,
                        length=r_len,
                        seq=seq,
                        cigar=cigar,
                    )
                )
        except ValueError:
            logger.warning(
                f"Contig {chrom} not found in BAM; skipping"
            )
        return reads

    def close(self):
        self._bam.close()


# ---------------------------------------------------------------------------
# Score computation
# ---------------------------------------------------------------------------


def compute_confirmation_score(
    reads: List[ReadRecord],
    mature_len: int,
    region_start: int = 0,
    flank: int = 5,
    cpm_target: float = 50.0,
):
    """Compute the three-signal composite confirmation score.
    Returns (conf_score, depth_score, entropy_score, length_score, frac_21_24nt).
    """
    n_reads = len(reads)

    # 1. Depth (CPM)
    cpm = (n_reads / 1_000_000) if n_reads > 0 else 0.0
    depth_score = min(cpm / cpm_target, 1.0)

    # 2. Uniformity — Shannon entropy across 5nt windows
    window_size = 5
    n_windows = max(mature_len // window_size, 1)
    window_counts = [0] * n_windows
    for read in reads:
        win_idx = (read.start - region_start) // window_size
        if 0 <= win_idx < n_windows:
            window_counts[win_idx] += 1

    total = sum(window_counts)
    fractions = (
        [c / total for c in window_counts] if total > 0 else [0.0] * n_windows
    )
    entropy_score = shannon_entropy(fractions)

    # 3. Length signature — fraction of 21-24nt reads
    canonical = sum(1 for r in reads if 21 <= r.length <= 24)
    frac_21_24nt = canonical / n_reads if n_reads > 0 else 0.0
    length_score = frac_21_24nt  # already 0-1

    conf_score = (
        0.33 * depth_score + 0.33 * entropy_score + 0.33 * length_score
    )
    return conf_score, depth_score, entropy_score, length_score, frac_21_24nt


# ---------------------------------------------------------------------------
# Image generation
# ---------------------------------------------------------------------------


def generate_confirmation_image(
    candidate: CandidateRecord,
    reads: List[ReadRecord],
    out_path: Path,
    flank: int = 5,
    max_reads: int = 50,
) -> None:
    """Generate IGV-like PNG showing coverage track + read tiles."""
    import matplotlib
    import matplotlib.pyplot as plt
    import numpy as np

    matplotlib.use("Agg")
    fig, (ax_track, ax_reads) = plt.subplots(
        2, 1, figsize=(12, 6), gridspec_kw={"height_ratios": [1, 3]}
    )

    mature_start = candidate.mature_start
    mature_end = candidate.mature_end
    region_start = mature_start - 50
    region_end = mature_end + 50

    # Coverage track: 10bp bins
    bins = np.arange(region_start, region_end + 10, 10)
    counts, _ = np.histogram([r.start for r in reads], bins=bins)
    ax_track.bar(bins[:-1], counts, width=10, color="steelblue", alpha=0.8)
    ax_track.set_xlim(region_start, region_end)
    ax_track.set_ylabel("Reads")
    ax_track.set_title(
        f"{candidate.miRNA_name} — {candidate.chrom}:{mature_start}-{mature_end} ({candidate.mature_strand})",
        fontsize=10,
    )

    # Read tiles
    shown = reads[:max_reads]
    for i, read in enumerate(shown):
        end_rel = min(read.end, region_end)
        color = "darkgreen" if candidate.mature_strand == "+" else "darkred"
        ax_reads.text(
            read.start + 1,
            i,
            read.seq[:50],
            va="center",
            fontsize=6,
            color=color,
        )
        ax_reads.axvspan(
            read.start,
            end_rel,
            ymin=(i / max_reads),
            ymax=((i + 1) / max_reads),
            color=color,
            alpha=0.15,
        )

    ax_reads.set_xlim(region_start, region_end)
    ax_reads.set_ylim(0, max_reads)
    ax_reads.set_ylabel("Reads (5'→3')")
    ax_reads.set_xlabel(f"{candidate.chrom}:{region_start}-{region_end}")

    # Mature region highlight
    ax_reads.axvspan(
        mature_start, mature_end, color="gold", alpha=0.5, label="mature miRNA"
    )
    ax_reads.axvline(
        mature_start - flank, color="orange", linestyle="--", linewidth=1
    )
    ax_reads.axvline(
        mature_end + flank, color="orange", linestyle="--", linewidth=1
    )
    ax_reads.legend(loc="upper right")
    plt.tight_layout()
    plt.savefig(out_path, dpi=100)
    plt.close()


# ---------------------------------------------------------------------------
# Output writers
# ---------------------------------------------------------------------------


def write_summary_tsv(results: List[ConfirmationResult], out_path: Path) -> None:
    fieldnames = [
        "sample_id",
        "miRNA_name",
        "chrom",
        "mature_start",
        "mature_end",
        "conf_score",
        "category",
        "depth_score",
        "entropy_score",
        "length_score",
        "read_count",
        "frac_21_24nt",
        "n_blocked",
        "png_file",
    ]
    with open(out_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for r in results:
            writer.writerow(
                {
                    "sample_id": r.sample_id,
                    "miRNA_name": r.candidate.miRNA_name,
                    "chrom": r.candidate.chrom,
                    "mature_start": r.candidate.mature_start,
                    "mature_end": r.candidate.mature_end,
                    "conf_score": round(r.conf_score, 4),
                    "category": r.category,
                    "depth_score": round(r.depth_score, 4),
                    "entropy_score": round(r.entropy_score, 4),
                    "length_score": round(r.length_score, 4),
                    "read_count": r.read_count,
                    "frac_21_24nt": round(r.frac_21_24nt, 4),
                    "n_blocked": r.n_blocked,
                    "png_file": r.png_file,
                }
            )


def write_qc(
    qc_path: Path,
    results: List[ConfirmationResult],
    args: argparse.Namespace,
) -> None:
    confirmed = sum(1 for r in results if r.category == "CONFIRMED")
    weak = sum(1 for r in results if r.category == "WEAK")
    unsupported = sum(1 for r in results if r.category == "UNSUPPORTED")
    total = len(results)
    sample_id = results[0].sample_id if results else (args.sample_id or "")
    out_dir = args.outdir if hasattr(args, "outdir") else str(
        Path(__file__).parent
    )
    qc = {
        "stage": "confirm-mature",
        "sample_id": sample_id,
        "total_candidates": total,
        "confirmed": confirmed,
        "weak": weak,
        "unsupported": unsupported,
        "conf_rate": round(confirmed / total, 4) if total > 0 else 0.0,
        "inputs": {
            "candidates_tsv": args.candidates_tsv,
            "bam": args.bam,
            "genome": args.genome,
            "blocklist": args.blocklist,
        },
        "params": {
            "depth_weight": 0.33,
            "entropy_weight": 0.33,
            "length_weight": 0.33,
            "mature_flank": 5,
            "read_tile_flank": 50,
            "max_reads_shown": 50,
        },
        "outputs": {
            "summary_tsv": str(Path(out_dir) / "confirmation_summary.tsv"),
            "png_dir": str(Path(out_dir) / sample_id),
        },
    }
    with open(qc_path, "w") as f:
        json.dump(qc, f, indent=2)


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------


def run_confirm_mature(args: argparse.Namespace) -> int:
    out_path = Path(args.outdir)
    out_path.mkdir(parents=True, exist_ok=True)

    candidates = []
    with open(args.candidates_tsv) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            name = (
                row.get("miRNA_name")
                or row.get("name")
                or row.get("miRNA")
                or ""
            )
            strand = row.get("mature_strand", row.get("strand", "+"))
            candidates.append(
                CandidateRecord(
                    miRNA_name=name,
                    chrom=row["chrom"],
                    mature_start=int(row["mature_start0"]),
                    mature_end=int(row["mature_end0"]),
                    mature_strand=strand,
                )
            )

    bam_reader = BamReader(args.bam, args.genome, blocklist_bam=args.blocklist)
    results: List[ConfirmationResult] = []
    sample_id = args.sample_id or Path(args.bam).stem

    for cand in candidates:
        reads = bam_reader.fetch_region(
            cand.chrom, cand.mature_start, cand.mature_end
        )
        mature_len = cand.mature_end - cand.mature_start
        conf_score, depth, entropy, length, frac = compute_confirmation_score(
            reads, mature_len, region_start=cand.mature_start
        )
        category = (
            "CONFIRMED"
            if conf_score >= 0.6
            else "WEAK"
            if conf_score >= 0.3
            else "UNSUPPORTED"
        )
        results.append(
            ConfirmationResult(
                candidate=cand,
                sample_id=sample_id,
                conf_score=conf_score,
                category=category,
                depth_score=depth,
                entropy_score=entropy,
                length_score=length,
                read_count=len(reads),
                frac_21_24nt=frac,
                reads=reads,
            )
        )

    bam_reader.close()

    sample_id = args.sample_id or Path(args.bam).stem

    # generate PNGs (optional — graceful degradation if matplotlib unavailable)
    png_dir = out_path / (sample_id or "sample")
    png_dir.mkdir(parents=True, exist_ok=True)
    for result in results:
        safe_name = (
            result.candidate.miRNA_name.replace("*", "star").replace(":", "-")
        )
        png_path = (
            png_dir
            / f"{safe_name}_{result.candidate.chrom}_{result.candidate.mature_start}_{result.candidate.mature_end}.png"
        )
        try:
            generate_confirmation_image(result.candidate, result.reads, png_path)
        except ImportError as exc:
            logger.warning(f"matplotlib unavailable ({exc}); skipping PNG for {result.candidate.miRNA_name}")
        result.png_file = str(png_path)

    write_summary_tsv(results, out_path / "confirmation_summary.tsv")
    write_qc(out_path / "qc_stage13_5.json", results, args)
    logger.info(f"Stage 13.5 complete: {len(results)} candidates assessed")
    return 0