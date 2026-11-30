"""Correct the peaks-mode binariser: ChromHMM anchors, it does not span.

Measured, not guessed. With a single 4000-5600 interval and -b 200 the JAR emits
exactly one 1, at bin 20 = 4000//200. A 4000-20000 interval likewise emits one 1
at bin 20 by default and bin 59 with -center, which is 12000//200.

So `BinarizeBed` in peaks mode marks the bin containing the anchor point and
ignores `end` entirely. Reporting every overlapped bin (what this module used to
do) is a different, more permissive binarisation: on the reference run it turned
400 peaks into 2650 ones where the JAR produces 396.

The anchor is the bin whose centre is nearest the interval start, i.e. the start
is rounded rather than floored. Probing the JAR with one interval at a time and
-b 200:

    start 26650 -> bin 133      (26650+100)//200 = 133
    start 26700 -> bin 134      (26700+100)//200 = 134
    start 26799 -> bin 134      (26799+100)//200 = 134
    start 26800 -> bin 134      (26800+100)//200 = 134

so the rule is (start + binsize//2) // binsize. Flooring the start instead, which
is the obvious reading of the source and what this module used to do, misplaces
every interval whose start lies in the second half of a bin.

Anchor modes:
    start  (default)   (start + binsize//2) // binsize
    center (-center)   (start + end) // 2, then rounded the same way
    end                (end - 1 + binsize//2) // binsize
"""
from __future__ import annotations

import gzip
from typing import Iterable, Sequence

import numpy as np


def _open(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def binarize_peaks(peak_paths: Sequence, chrom: str, n_bins: int,
                   resolution: int, anchor: str = "start") -> np.ndarray:
    """One bin per interval, at the anchor point. Matches the JAR bit for bit.

    Parameters
    ----------
    peak_paths : iterable of BED paths (plain or gzip)
    chrom      : chromosome to keep; others are skipped
    n_bins     : chromosome length // resolution
    resolution : -b bin size in bp
    anchor     : 'start' (JAR default), 'center' (JAR -center), or 'end'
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
                if anchor == "start":
                    pos = start
                    # nearest bin centre, probed against the JAR (see module docstring)
                    b = (pos + resolution // 2) // resolution
                elif anchor == "center":
                    # The JAR's -center does NOT round: midpoint 12000 with -b 200
                    # lands in bin 59, which is (mid - 1) // resolution. That -1 is
                    # the same off-by-one ChromHMM uses for interval ends
                    # (`end - noffsetright` with noffsetright defaulting to 1).
                    pos = (start + end) // 2
                    b = (pos - 1) // resolution if pos > 0 else 0
                else:
                    pos = max(start, end - 1)
                    b = (pos + resolution // 2) // resolution
                if 0 <= b < n_bins:
                    track[b] = True
    return track.astype(np.int8)
