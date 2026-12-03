"""
fast_fold.py -- speed helpers added for the speed study (2026-12).

* fold_many(): fold a list of sequences with RNAfold, de-duplicating identical
  sequences and running several RNAfold processes in parallel.  Each chunk is
  folded by the SAME `run_rnafold_batch` used by the original pipeline, so the
  (structure, mfe) returned for any sequence is byte-identical to the original.
"""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
from typing import Dict, Iterable, List, Optional, Tuple

from .parallel import run_rnafold_batch

FoldCache = Dict[str, Tuple[str, float]]


def _norm(s: str) -> str:
    return s.upper().replace("T", "U")


def fold_many(
    seqs: Iterable[str],
    threads: int = 1,
    cache: Optional[FoldCache] = None,
    rnafold_bin: str = "RNAfold",
    timeout: int = 3600,
    chunk: int = 2000,
) -> FoldCache:
    """Return {normalised_seq: (struct, mfe)} for every input sequence."""
    cache = {} if cache is None else cache
    todo: List[str] = []
    seen = set()
    for s in seqs:
        k = _norm(s)
        if k in cache or k in seen:
            continue
        seen.add(k)
        todo.append(k)
    if not todo:
        return cache
    threads = max(1, int(threads))
    # several chunks per thread to balance load
    n_chunks = max(threads * 4, (len(todo) + chunk - 1) // chunk)
    size = max(1, (len(todo) + n_chunks - 1) // n_chunks)
    parts = [todo[i:i + size] for i in range(0, len(todo), size)]

    def _run(part: List[str]):
        res = run_rnafold_batch(part, rnafold_bin=rnafold_bin, timeout=timeout)
        while len(res) < len(part):
            res.append(("", 0.0))
        return part, res[: len(part)]

    if threads == 1 or len(parts) == 1:
        for p in parts:
            for s, r in zip(*_run(p)):
                cache[s] = r
    else:
        with ThreadPoolExecutor(max_workers=threads) as ex:
            for part, res in ex.map(_run, parts):
                for s, r in zip(part, res):
                    cache[s] = r
    return cache
