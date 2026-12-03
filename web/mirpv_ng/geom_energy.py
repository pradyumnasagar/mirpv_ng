# mirpv_ng/geom_energy.py

"""
Energy-related features for hairpins.

Implements:
- adjusted MFE (MFE / length)
- optional helper to compute MFE for a subsequence if needed
"""

from __future__ import annotations

from typing import Tuple, Dict


def compute_adjusted_mfe(mfe: float, length: int) -> float:
    """
    Adjusted MFE = MFE / length.
    Protect against division by zero.
    """
    L = max(length, 1)
    return float(mfe) / float(L)


def energy_features_global(mfe: float, seq_len: int) -> Dict[str, float]:
    """
    Convenience wrapper: returns global energy features.
    """
    return {
        "mfe": float(mfe),
        "adj_mfe": compute_adjusted_mfe(mfe, seq_len),
    }
