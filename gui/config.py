# gui/config.py
"""
Shared constants and stage parameter definitions.
Both gui/mirpv.py and gui/tabs.py import from here to break circular imports.
"""

from __future__ import annotations

from typing import Dict, List, Any

DEFAULT_ADAPTER = "TGGAATTCTCGGGTGCCAAGG"

STAGE_PARAMS: Dict[str, List[Dict[str, Any]]] = {
    "score-fasta": [
        {"flag": "--max-hairpin-len", "type": "int", "default": 120, "help": "Max hairpin length for direct scoring"},
        {"flag": "--max-seq-only-len", "type": "int", "default": 5000, "help": "Max sequence length for window scanning"},
        {"flag": "--window-len", "type": "int", "default": 100, "help": "Scanning window length"},
        {"flag": "--step", "type": "int", "default": 20, "help": "Scanning window step"},
        {"flag": "--tier1-min-pairs", "type": "int", "default": 18, "help": "Tier1 min base pairs"},
        {"flag": "--tier1-min-mfe", "type": "float", "default": -15.0, "help": "Tier1 min MFE threshold"},
    ],
    "fastq-to-peaks": [
        {"flag": "--max-multimaps", "type": "int", "default": 50, "help": "Max alignments per read"},
        {"flag": "--island-gap", "type": "int", "default": 50, "help": "Gap to merge nearby coverage islands"},
        {"flag": "--min-depth", "type": "int", "default": 5, "help": "Min read depth for island"},
        {"flag": "--min-cpm", "type": "float", "default": 0.5, "help": "Min CPM for island"},
        {"flag": "--smooth-w", "type": "int", "default": 1, "help": "Smoothing window size"},
        {"flag": "--peak-distance", "type": "int", "default": 5, "help": "Min distance between peaks"},
        {"flag": "--peak-micromerge", "type": "int", "default": 8, "help": "Micromerge distance for peaks"},
        {"flag": "--scipy-prominence", "type": "float", "default": None, "help": "SciPy prominence (auto if None)"},
        {"flag": "--scipy-width-min", "type": "float", "default": 2, "help": "SciPy min peak width"},
        {"flag": "--scipy-width-max", "type": "float", "default": None, "help": "SciPy max peak width (None=auto)"},
        {"flag": "--fallback-prom-frac", "type": "float", "default": 0.0, "help": "Fallback prominence fraction"},
        {"flag": "--support-window", "type": "int", "default": 15, "help": "Support window size"},
        {"flag": "--hard-frac-20-24", "type": "float", "default": 0.0, "help": "Hard fraction 20-24nt reads"},
        {"flag": "--disable-hard-length-prefilter", "type": "bool", "default": False, "help": "Disable hard length prefilter"},
        {"flag": "--anchor-unique-dominance", "type": "float", "default": 0.50, "help": "Anchor unique dominance"},
        {"flag": "--anchor-unique-prec5p", "type": "float", "default": 0.70, "help": "Anchor unique 5' precision"},
        {"flag": "--anchor-multi-dominance", "type": "float", "default": 0.60, "help": "Anchor multi dominance"},
        {"flag": "--anchor-multi-prec5p", "type": "float", "default": 0.85, "help": "Anchor multi 5' precision"},
        {"flag": "--repeat-multi-prec5p", "type": "float", "default": 0.90, "help": "Repeat multi 5' precision"},
        {"flag": "--repeat-multi-dominance", "type": "float", "default": 0.70, "help": "Repeat multi dominance"},
        {"flag": "--blocklist-mismatches", "type": "int", "default": 0, "help": "Blocklist alignment mismatches"},
        {"flag": "--blocklist-max-align", "type": "int", "default": 1, "help": "Max blocklist alignments"},
    ],
    "candidates-to-scored": [
        {"flag": "--max-hairpin-len", "type": "int", "default": 120, "help": "Max hairpin length"},
        {"flag": "--max-seq-only-len", "type": "int", "default": 5000, "help": "Max sequence-only scan length"},
        {"flag": "--window-len", "type": "int", "default": 120, "help": "Scanning window length"},
        {"flag": "--step", "type": "int", "default": 3, "help": "Scanning window step"},
        {"flag": "--tier1-min-pairs", "type": "int", "default": 18, "help": "Tier1 min base pairs"},
        {"flag": "--tier1-min-mfe", "type": "float", "default": -15.0, "help": "Tier1 min MFE"},
    ],
    "peaks-to-known": [
        {"flag": "--min-mature-overlap-bp", "type": "int", "default": 10, "help": "Min mature overlap (bp)"},
        {"flag": "--mature-query-pad", "type": "int", "default": 2, "help": "Mature query padding"},
        {"flag": "--center-tol", "type": "int", "default": 2, "help": "Peak center tolerance"},
    ],
    "peaks-to-finalists": [
        {"flag": "--known-atyp-min-rf", "type": "float", "default": 0.55, "help": "Known-atypical min RF score"},
        {"flag": "--novel-high-min-rf", "type": "float", "default": 0.65, "help": "Novel-high min RF score"},
        {"flag": "--known-atyp-min-rf-repeat", "type": "float", "default": 0.65, "help": "Known-atypical min RF (repeat)"},
        {"flag": "--novel-high-min-rf-repeat", "type": "float", "default": 0.75, "help": "Novel-high min RF (repeat)"},
        {"flag": "--re-min-rf", "type": "float", "default": 0.30, "help": "Read evidence: min RF for two-arm Dicer-like calls"},
        {"flag": "--re-min-reads", "type": "int", "default": 5, "help": "Read evidence: min reads inside hairpin"},
        {"flag": "--re-min-frac-20-24", "type": "float", "default": 0.6, "help": "Read evidence: min fraction of 20-24 nt reads"},
        {"flag": "--re-min-prec5p", "type": "float", "default": 0.5, "help": "Read evidence: min 5' precision of dominant arm"},
        {"flag": "--re-min-arm-reads", "type": "int", "default": 1, "help": "Read evidence: min reads per arm"},
    ],
    "predict-mature": [
        {"flag": "--loop-buffer", "type": "int", "default": 0, "help": "Loop buffer distance"},
        {"flag": "--fallback-loop-buffer", "type": "int", "default": 10, "help": "Fallback loop buffer"},
        {"flag": "--lengths", "type": "str", "default": "18,19,20,21,22,23,24", "help": "Mature lengths (comma-sep)"},
        {"flag": "--max-per-arm", "type": "int", "default": 40, "help": "Max candidates per arm"},
        {"flag": "--min-paired-context", "type": "int", "default": 4, "help": "Min paired context"},
        {"flag": "--fallback-max-per-arm", "type": "int", "default": 160, "help": "Fallback max per arm"},
        {"flag": "--fallback-min-paired-context", "type": "int", "default": 0, "help": "Fallback min paired context"},
    ],
}