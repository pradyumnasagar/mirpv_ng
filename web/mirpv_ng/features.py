# mirpv_ng/features.py
"""
Feature extraction module for miRPV-NG.

This module provides functions to compute structural and sequence features
from RNA sequences and their secondary structures. Features are used for
machine learning classification of pre-miRNA candidates.

Feature Sets:
    - **core36**: Compact baseline feature set (~15 features)
    - **extended**: Full feature set including dinucleotides, PGS, and tier2 (~80+ features)

Example:
    >>> from mirpv_ng.features import run_rnafold, extended_features
    >>> struct, mfe = run_rnafold("GGCCAUUAGGCC")
    >>> feats = extended_features("GGCCAUUAGGCC", struct, mfe)
"""

from __future__ import annotations

import argparse
import gzip
import logging
import re
import subprocess
from pathlib import Path
from typing import Dict, List, Tuple, TYPE_CHECKING

logger = logging.getLogger(__name__)

import numpy as np

if TYPE_CHECKING:
    import pandas as pd

from .geom_stem_features import compute_pair_composition, compute_helix_stats
from .geom_energy import energy_features_global
from .geom_bulges import compute_bulge_features
from .pgs_features import compute_pgs_features

from .tier_filters import Tier2Config, tier2_soft_features

# ----------------- RNAfold wrapper ----------------- #

def parse_rnafold_struct_line(line: str) -> Tuple[str, float]:
    """Parse a single ViennaRNA output line of the form 'STRUCTURE (MFE)'.

    Shared by run_rnafold (single-sequence) and parallel.run_rnafold_batch
    (multi-sequence) to keep parsing logic in one place.

    Returns:
        (structure, mfe) where structure is dot-bracket and mfe is kcal/mol.

    Raises:
        ValueError: If the line cannot be parsed.
    """
    parts = line.split()
    if len(parts) < 2:
        raise ValueError(f"Cannot parse RNAfold struct line: {line!r}")
    struct = parts[0]
    mfe = float(parts[-1].strip("()"))
    return struct, mfe


def run_rnafold(seq: str, rnafold_bin: str = "RNAfold") -> Tuple[str, float]:
    """
    Run ViennaRNA RNAfold on a single RNA sequence.
    
    Computes the minimum free energy (MFE) secondary structure prediction
    using the ViennaRNA RNAfold program.
    
    Args:
        seq: RNA/DNA sequence (T is automatically converted to U).
        rnafold_bin: Path to RNAfold executable. Defaults to "RNAfold".
    
    Returns:
        Tuple of (structure, mfe) where:
            - structure: Dot-bracket notation string (e.g., "(((...)))")
            - mfe: Minimum free energy in kcal/mol (negative values are stable)
    
    Raises:
        RuntimeError: If RNAfold fails or produces unexpected output.
    
    Example:
        >>> struct, mfe = run_rnafold("GGCCAUUAGGCC")
        >>> print(struct)  # "((((....))))"
        >>> print(mfe)     # -5.4
    """
    seq = seq.strip().upper().replace("T", "U")
    if not seq:
        return "", 0.0

    non_acgu = re.sub(r'[ACGU]', '', seq)
    if non_acgu:
        logger.warning(
            "[RNAfold] Input contains %d non-ACGU character(s): %s",
            len(non_acgu), set(non_acgu),
        )

    proc = subprocess.Popen(
        [rnafold_bin, "--noPS"],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    # FIX-3: Add a 2-minute per-sequence timeout. A hung RNAfold would
    # otherwise block a worker indefinitely. On timeout, return empty
    # struct (the caller will get zeroed features, which fails the
    # Tier-1 filter and drops the candidate -- same as parse error).
    try:
        out, err = proc.communicate(seq + "\n", timeout=120)
    except subprocess.TimeoutExpired:
        proc.kill()
        proc.communicate()
        logger.warning(
            "[RNAfold] timeout (>120s) for sequence of length %d; returning empty",
            len(seq),
        )
        return "", 0.0
    if proc.returncode != 0:
        raise RuntimeError(f"RNAfold failed: {err}")

    lines = [l for l in out.strip().splitlines() if l.strip()]
    if len(lines) < 2:
        raise RuntimeError(f"Unexpected RNAfold output:\n{out}")

    struct, mfe = parse_rnafold_struct_line(lines[1])
    return struct, mfe


# ----------------- core 36-ish features ----------------- #

def core36_features(seq: str, struct: str, mfe: float) -> Dict[str, float]:
    """
    Compute the core baseline feature set for RNA hairpin classification.
    
    This compact feature set includes ~15 features covering sequence composition,
    secondary structure statistics, and thermodynamic properties.
    
    Args:
        seq: RNA sequence (T is converted to U internally).
        struct: Dot-bracket secondary structure notation.
        mfe: Minimum free energy from RNAfold (kcal/mol).
    
    Returns:
        Dictionary mapping feature names to float values. Keys include:
            - len: Sequence length
            - gc_frac, au_frac: GC and AU content fractions
            - num_pairs, paired_frac: Base pair statistics
            - num_loops, mean_loop_size, max_loop_size: Loop statistics
            - num_bulges, bulge_density: Bulge statistics
            - mfe, mfe_per_nt: Thermodynamic features
    
    Example:
        >>> feats = core36_features("GGCCAUUAGGCC", "((((....))))", -5.4)
        >>> print(feats["gc_frac"])  # ~0.67
    """
    feats: Dict[str, float] = {}
    seq_u = seq.upper().replace("T", "U")
    L = max(len(seq_u), 1)

    A = seq_u.count("A")
    C = seq_u.count("C")
    G = seq_u.count("G")
    U = seq_u.count("U")

    feats["len"] = float(L)
    feats["gc_frac"] = (G + C) / L
    feats["au_frac"] = (A + U) / L
    feats["g_frac"] = G / L
    feats["c_frac"] = C / L
    feats["a_frac"] = A / L
    feats["u_frac"] = U / L

    n_pairs = struct.count("(")
    feats["num_pairs"] = float(n_pairs)
    feats["paired_frac"] = n_pairs * 2.0 / L if L > 0 else 0.0
    feats["unpaired_frac"] = 1.0 - feats["paired_frac"]

    num_loops, mean_loop, max_loop, loop_unpaired_fraction = classify_loops(struct)
    feats["num_loops"] = float(num_loops)
    feats["mean_loop_size"] = mean_loop
    feats["max_loop_size"] = float(max_loop)
    feats["loop_unpaired_frac"] = loop_unpaired_fraction

    num_bulges, bulge_density = bulge_stats(struct)
    feats["num_bulges"] = float(num_bulges)
    feats["bulge_density"] = bulge_density

    feats["mfe"] = float(mfe)
    feats["mfe_per_nt"] = float(mfe) / L

    return feats


# ----------------- extended feature set ----------------- #

def extended_features(seq: str, struct: str, mfe: float, tier2_cfg: Tier2Config = Tier2Config(enabled=False)) -> Dict[str, float]:
    """
    Compute the extended feature set for RNA hairpin classification.
    
    This comprehensive feature set (~80+ features) includes all core36 features
    plus dinucleotide frequencies, trinucleotide motifs, segment-wise GC/pairing,
    pair composition, helix statistics, bulge features, PGS features, and
    optional tier-2 soft-gating features.
    
    Args:
        seq: RNA sequence (T is converted to U internally).
        struct: Dot-bracket secondary structure notation.
        mfe: Minimum free energy from RNAfold (kcal/mol).
        tier2_cfg: Configuration for tier-2 soft-gating features.
            Defaults to disabled.
    
    Returns:
        Dictionary mapping feature names to float values. Includes:
            - All core36 features
            - di_*: 16 dinucleotide frequencies (di_AA, di_AC, ...)
            - tri_*: Selected trinucleotide motifs (tri_UGU, tri_GCG, ...)
            - seg*_gc, seg*_paired_frac: 4-segment features
            - pgs_*: Position-specific geometric scoring features
            - tier2_*: Soft-gating penalty features (if enabled)
    
    Example:
        >>> feats = extended_features(seq, struct, mfe)
        >>> print(len(feats))  # ~80+ features
    """
    feats: Dict[str, float] = {}
    core = core36_features(seq, struct, mfe)
    feats.update(core)

    seq_u = seq.upper().replace("T", "U")
    L = max(len(seq_u), 1)

    # Global energy
    feats.update(energy_features_global(mfe, L))

    # Composition and imbalance
    A = seq_u.count("A")
    C = seq_u.count("C")
    G = seq_u.count("G")
    U = seq_u.count("U")

    feats["pct_A"] = A / L
    feats["pct_C"] = C / L
    feats["pct_G"] = G / L
    feats["pct_U"] = U / L

    ga = G + A
    cu = C + U
    feats["imbalance_GA_CU"] = abs(ga - cu) / L
    feats["imbalance_G_C"] = abs(G - C) / L

    # Dinucleotides
    dinucs = [
        "AA", "AC", "AG", "AU",
        "CA", "CC", "CG", "CU",
        "GA", "GC", "GG", "GU",
        "UA", "UC", "UG", "UU",
    ]
    di_den = max(L - 1, 1)
    for di in dinucs:
        feats[f"di_{di}"] = seq_u.count(di) / di_den

    # Simple tri-nucs
    tri_targets = ["UGU", "UGUG", "GUG", "GCG", "CGC", "AUG"]
    tri_den = max(L - 2, 1)
    for tri in tri_targets:
        feats[f"tri_{tri}"] = seq_u.count(tri) / tri_den

    # Segment-wise GC/paired
    seg_feats = segment_gc_and_pairing(seq_u, struct, n_segments=4)
    feats.update(seg_feats)

    # Pair composition + helix stats
    feats.update(compute_pair_composition(seq_u, struct))
    feats.update(compute_helix_stats(struct))

    # Bulge features
    feats.update(compute_bulge_features(seq_u, struct))

    # PGS features
    feats.update(compute_pgs_features(seq_u, struct))
    
    # Tier-2 soft gating (added features; not filters)
    feats.update(tier2_soft_features(seq_u, struct, mfe, tier2_cfg))


    return feats


# ----------------- FASTA helpers ----------------- #

def read_fasta(path: str) -> List[Tuple[str, str]]:
    records: List[Tuple[str, str]] = []
    current_id: str | None = None
    current_seq: List[str] = []

    _VALID_BASES = set("ACGTUacgtu")

    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_id is not None:
                    joined = "".join(current_seq)
                    bad = set(joined.upper()) - _VALID_BASES
                    if bad:
                        logger.warning(
                            "[read_fasta] Seq '%s' contains non-ACGTU chars: %s",
                            current_id, bad,
                        )
                    records.append((current_id, joined))
                current_id = line[1:].split()[0]
                current_seq = []
            else:
                current_seq.append(line)
    if current_id is not None:
        joined = "".join(current_seq)
        bad = set(joined.upper()) - _VALID_BASES
        if bad:
            logger.warning(
                "[read_fasta] Seq '%s' contains non-ACGTU chars: %s",
                current_id, bad,
            )
        records.append((current_id, joined))
    return records


# ----------------- dot-bracket helpers ----------------- #

def classify_loops(struct: str) -> Tuple[int, float, int, float]:
    n = len(struct)
    loop_runs: List[int] = []
    loop_positions = set()

    i = 0
    while i < n:
        if struct[i] == ".":
            start = i
            while i < n and struct[i] == ".":
                i += 1
            end = i
            left = struct[start - 1] if start > 0 else None
            right = struct[end] if end < n else None
            if left in ("(", ")") and right in ("(", ")"):
                loop_runs.append(end - start)
                loop_positions.update(range(start, end))
        else:
            i += 1

    if not loop_runs:
        return 0, 0.0, 0, 0.0

    num_loops = len(loop_runs)
    mean_loop = float(np.mean(loop_runs))
    max_loop = int(np.max(loop_runs))
    loop_unpaired_fraction = len(loop_positions) / n if n > 0 else 0.0

    return num_loops, mean_loop, max_loop, loop_unpaired_fraction


def bulge_stats(struct: str) -> Tuple[int, float]:
    n = len(struct)
    bulge_positions = set()
    for i, c in enumerate(struct):
        if c != ".":
            continue
        left = struct[i - 1] if i > 0 else None
        right = struct[i + 1] if i < n - 1 else None
        if left in ("(", ")") or right in ("(", ")"):
            bulge_positions.add(i)
    num_bulges = len(bulge_positions)
    bulge_density = num_bulges / n if n > 0 else 0.0
    return num_bulges, bulge_density


def segment_gc_and_pairing(
    seq: str,
    struct: str,
    n_segments: int = 4,
) -> Dict[str, float]:
    L = len(seq)
    if L == 0 or n_segments <= 0:
        return {}

    seg_len = max(L // n_segments, 1)
    feats: Dict[str, float] = {}

    seg_gc: List[float] = []
    seg_paired: List[float] = []

    for i in range(n_segments):
        start = i * seg_len
        end = L if i == n_segments - 1 else min(L, (i + 1) * seg_len)
        if start >= L:
            seg_gc.append(0.0)
            seg_paired.append(0.0)
            continue

        seg_seq = seq[start:end]
        seg_struct = struct[start:end]

        seg_L = max(len(seg_seq), 1)
        G = seg_seq.count("G")
        C = seg_seq.count("C")
        gc_frac = (G + C) / seg_L
        paired_frac = seg_struct.count("(") * 2.0 / seg_L if seg_L > 0 else 0.0

        seg_gc.append(gc_frac)
        seg_paired.append(paired_frac)

        feats[f"seg{i+1}_gc"] = gc_frac
        feats[f"seg{i+1}_paired_frac"] = paired_frac

    feats["gc_grad_last_first"] = seg_gc[-1] - seg_gc[0]
    feats["paired_grad_last_first"] = seg_paired[-1] - seg_paired[0]

    return feats


# ----------------- batch feature computation ----------------- #

def compute_features_for_sequences(
    records: List[Tuple[str, str]],
    feature_set: str = "extended",
    rnafold_bin: str = "RNAfold",
    tier2_enabled: bool = False
) -> "pd.DataFrame":
    try:
        import pandas as pd
    except ImportError as exc:  # pragma: no cover - runtime dependency
        raise ImportError(
            "compute_features_for_sequences requires pandas. "
            "Install the project dependencies or add pandas to your environment."
        ) from exc

    rows: List[Dict[str, object]] = []
    for rid, seq in records:
        struct, mfe = run_rnafold(seq, rnafold_bin=rnafold_bin)
        if feature_set == "core36":
            feats = core36_features(seq, struct, mfe)
        elif feature_set == "extended":
            tier2_cfg = Tier2Config(enabled=tier2_enabled)
            feats = extended_features(seq, struct, mfe, tier2_cfg=tier2_cfg)
        else:
            raise ValueError(f"Unknown feature_set: {feature_set}")

        row: Dict[str, object] = {"id": rid, "seq": seq, "struct": struct, "mfe": mfe}
        row.update(feats)
        rows.append(row)
    return pd.DataFrame(rows)


# ----------------- CLI ----------------- #

def main() -> None:
    ap = argparse.ArgumentParser(
        description="Compute hairpin features from FASTA using RNAfold."
    )
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--feature-set", choices=["core36", "extended"], default="extended")
    ap.add_argument("--rnafold-bin", default="RNAfold")
    ap.add_argument("--out-csv", required=True)
    args = ap.parse_args()

    records = read_fasta(args.fasta)
    print(f"[features] Loaded {len(records)} sequences from {args.fasta}")

    df = compute_features_for_sequences(
        records, feature_set=args.feature_set, rnafold_bin=args.rnafold_bin
    )
    out_path = Path(args.out_csv)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, index=False)
    print(f"[features] Wrote features to {out_path}")


if __name__ == "__main__":
    main()
