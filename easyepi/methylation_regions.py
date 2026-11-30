"""Differentially methylated regions from per-site statistics.

Why this exists
---------------
`differential_methylation` compares single sites. A per-site test cannot borrow
strength across neighbouring CpGs, so a real difference spread over a few
hundred base pairs is split into several weak site p-values and none of them
survives correction. That is the job of a region caller.

How regions are built
---------------------
Neighbouring *significant* sites are merged when they are on the same
chromosome, within `max_gap` bp, and agree in direction. Merging on direction is
what DSS does: sites moving opposite ways are not one region, and joining them
would produce a region whose mean delta is near zero.

This is not DSS. DSS estimates a region statistic from a beta-binomial fit with
a dispersion parameter borrowed across sites; here a region is summarised with
Fisher's method over the member site p-values, with the direction required to be
consistent. Fisher treats sites as independent, which neighbouring CpGs are not,
so region p-values are anti-conservative. That limitation is reported in the
result, not hidden.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .core.stats import benjamini_hochberg

__all__ = ["call_dmrs", "dmr_summary"]

# A region needs at least this many member sites by default: a single site is
# already reported by the per-site test and calling it a "region" adds nothing.
DEFAULT_MIN_SITES = 3


REGION_COLUMNS = [
    "chrom",
    "start",
    "end",
    "n_sites",
    "mean_delta",
    "region_p",
    "q_value",
    "direction",
    "called",
]


def _empty_regions() -> pd.DataFrame:
    """The region schema with no rows, for a caller that found nothing.

    Written out with dtypes that survive a round trip: `chrom` and `direction`
    stay object columns so a consumer reading an empty table back does not get a
    float chromosome column.
    """
    return pd.DataFrame(
        {
            c: pd.Series(dtype="object" if c in ("chrom", "direction") else "float64")
            for c in REGION_COLUMNS
        }
    )


def call_dmrs(
    sites: pd.DataFrame,
    *,
    p_column: str = "p_value",
    delta_column: str = "delta_beta",
    select_column: str | None = None,
    max_gap: int = 500,
    site_p_cutoff: float = 0.05,
    region_p_cutoff: float = 0.05,
    min_sites: int = DEFAULT_MIN_SITES,
    fdr: bool = True,
) -> pd.DataFrame:
    """Merge significant neighbouring sites into regions.

    Parameters
    ----------
    sites
        Output of :func:`differential_methylation`, or any frame with
        `chrom`, `start`, `end`, a p-value column and a delta column.
    p_column
        The per-site p-value that Fisher's method combines. Must be the raw
        test p-value: an already-corrected q-value would be corrected twice.
    select_column
        The column that decides which sites are candidates for merging.
        Defaults to `p_column`; pass the site-level adjusted column (for
        `differential_methylation`, `padj`) to select at a site-level FDR while
        Fisher still combines the raw p-values.
    max_gap
        Largest distance between the end of one site and the start of the next
        for them to be considered neighbours.
    site_p_cutoff
        Sites whose `select_column` value is above this are not candidates for
        merging.
    region_p_cutoff
        Regions above this after correction are returned but marked as not
        called, so the frame always describes what was examined.
    min_sites
        Regions with fewer member sites are dropped as regions.

    Returns
    -------
    DataFrame with one row per region. Columns: `chrom`, `start`, `end`,
    `n_sites`, `mean_delta`, `region_p`, `q_value`, `direction`, `called`.
    """
    select_column = select_column or p_column
    required = {"chrom", "start", "end", p_column, select_column, delta_column}
    missing = required - set(sites.columns)
    if missing:
        raise ValueError(f"sites frame is missing columns: {sorted(missing)}")
    if max_gap < 0:
        raise ValueError("max_gap must be non-negative")
    if min_sites < 1:
        raise ValueError("min_sites must be at least 1")

    if sites.empty:
        return _empty_regions()

    frame = sites.loc[np.isfinite(sites[p_column]) & np.isfinite(sites[delta_column])].copy()
    frame = frame.sort_values(["chrom", "start"], kind="mergesort").reset_index(drop=True)
    candidates = frame[frame[select_column] <= site_p_cutoff]

    regions: list[dict[str, Any]] = []
    for chrom, block in candidates.groupby("chrom", sort=False):
        current: list[int] = []

        def flush() -> None:
            if len(current) < min_sites:
                current.clear()
                return
            members = block.loc[current]
            # Fisher over member p-values; requires p > 0
            pvals = np.clip(members[p_column].to_numpy(float), 1e-300, 1.0)
            stat = -2.0 * np.log(pvals).sum()
            region_p = float(stats.chi2.sf(stat, 2 * len(pvals)))
            deltas = members[delta_column].to_numpy(float)
            regions.append(
                {
                    "chrom": chrom,
                    "start": int(members["start"].min()),
                    "end": int(members["end"].max()),
                    "n_sites": int(len(members)),
                    "mean_delta": float(deltas.mean()),
                    "region_p": region_p,
                    "direction": "hyper" if deltas.mean() > 0 else "hypo",
                }
            )
            current.clear()

        for idx, row in block.iterrows():
            if current:
                prev = block.loc[current[-1]]
                same_direction = np.sign(row[delta_column]) == np.sign(prev[delta_column])
                close_enough = (int(row["start"]) - int(prev["end"])) <= max_gap
                if not (same_direction and close_enough):
                    flush()
            current.append(idx)
        flush()

    if not regions:
        return _empty_regions()

    out = pd.DataFrame(regions)
    out["q_value"] = benjamini_hochberg(out["region_p"].to_numpy(float)) if fdr else out["region_p"]
    out["called"] = (out["q_value" if fdr else "region_p"] <= region_p_cutoff) & (
        out["n_sites"] >= min_sites
    )
    out = out.sort_values(["chrom", "start"], kind="mergesort").reset_index(drop=True)
    return out[REGION_COLUMNS]


def dmr_summary(regions: pd.DataFrame, *, fdr: bool = True) -> dict[str, Any]:
    """Describe what a DMR call found, including what it cannot claim."""
    total = int(len(regions))
    called = int(regions["called"].sum()) if total else 0
    return {
        "regions": total,
        "called": called,
        "hyper": int((regions.loc[regions["called"], "direction"] == "hyper").sum()) if total else 0,
        "hypo": int((regions.loc[regions["called"], "direction"] == "hypo").sum()) if total else 0,
        "correction": "BH" if fdr else "none",
        "method": "Fisher over member site p-values, direction-consistent merging",
        "limits": (
            "Fisher assumes member sites are independent; neighbouring CpGs are not, so "
            "region p-values are anti-conservative. This is not a beta-binomial region "
            "model and is not equivalent to DSS or metilene."
        ),
    }
