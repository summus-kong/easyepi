"""Binarise BED intervals the way ChromHMM's ``BinarizeBed -peaks`` does.

Measured against the JAR, one interval at a time, with ``-b 200`` on a 5 Mb
chromosome. Every probe below prints the full set of marked bins, not just the
first one -- an earlier version of this module read only ``flatnonzero(...)[0]``,
saw ``20`` for a 4000-20000 interval, and concluded the JAR marked a single bin.
It marks sixteen thousand bases' worth:

    4000-20000  -> bins 20..99   (80 bins; 4000//200=20, 19999//200=99)
    4000-5600   -> bins 20..27   ( 8 bins; 5599//200=27)
       0-1000   -> bins  0..4    ( 5 bins;  999//200=4)
    4199-4200   -> bin  20       ( 1 bin)

So the rule is interval coverage: mark every bin the half-open interval
``[start, end)`` touches, i.e. ``start // binsize`` through ``(end - 1) // binsize``
inclusive. ``end`` participates; nothing is anchored to a single point.

``-center`` changes nothing for BED input: the same four probes give identical
output with and without the flag. The Java source applies it only in the branch
that handles reads which have not been extended yet (``Preprocessing.java:303``),
which BED input never reaches. ``anchor="center"`` is therefore kept as an alias
for ``"start"`` so a caller can mirror a JAR command line; ``anchor="start"`` and
``anchor="center"`` are the only useful values, and both mean coverage.

History worth knowing: commit 538a8e0 replaced this coverage rule with a
single-anchor rule on the strength of the misread probe described above. That was
a regression -- on 400 random 200-2000 bp intervals the JAR marks 2470 bins where
the anchored version marked 394. Narrow peaks hid it, because a 200 bp interval
covers one bin either way.
"""
from __future__ import annotations

import gzip
from typing import Sequence

import numpy as np


def _open(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def binarize_peaks(peak_paths: Sequence, chrom: str, n_bins: int,
                   resolution: int, anchor: str = "start") -> np.ndarray:
    """Mark every bin the interval touches. Matches the JAR bit for bit.

    A bin is 1 when any part of ``[start, end)`` falls inside it, i.e. bins
    ``start // resolution`` through ``(end - 1) // resolution`` inclusive. The
    JAR is not anchoring to a single point; see the module docstring for the
    measurements, and for why an earlier version of this function did.

    Parameters
    ----------
    peak_paths : iterable of BED paths (plain or gzip)
    chrom      : chromosome to keep; others are skipped
    n_bins     : chromosome length // resolution
    resolution : -b bin size in bp
    anchor     : 'start' or 'center'. Both mean coverage -- the JAR's -center
                 flag is a no-op on BED input (Preprocessing.java:303 only
                 applies it to unextended reads). 'end' is accepted for
                 symmetry and behaves the same way.
    """
    if anchor not in ("start", "center", "end"):
        raise ValueError(f"anchor must be start, center or end, got {anchor!r}")

    track = np.zeros(n_bins, dtype=bool)
    for path in peak_paths:
        with _open(path) as fh:
            for line in fh:
                if not line.strip() or line[0] in "#" or line.startswith(
                        ("track", "browser")):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 3 or f[0] != chrom:
                    continue
                try:
                    start, end = int(f[1]), int(f[2])
                except ValueError:
                    continue
                # Interval coverage, exactly as the JAR does it. `-center` is a
                # no-op on BED input, so `center` and `start` share a branch.
                lo = max(0, start // resolution)
                hi = min(n_bins - 1, (end - 1) // resolution)
                if hi >= lo:
                    track[lo:hi + 1] = True
    return track.astype(np.int8)
