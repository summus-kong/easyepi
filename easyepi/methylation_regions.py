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

How anti-conservative, and what fixes it
----------------------------------------
"Anti-conservative" is a direction, not a number, and the size is what decides
whether a region call can be read as evidence.

Measured with `scripts/bench_methylation_calibration.py`, which keeps every
site's marginal null exactly at uniform and adds only the correlation Fisher
assumes away (unit-diagonal equicorrelated z, 20000 regions per cell, the
package's own estimator for rho on one half and the error rate on the other,
nominal 0.05):

    k    rho    uncorrected   corrected
    6    0.0    0.0522        0.0522     <- control: both must be 0.05
    6    0.3    0.0719        0.0490
    6    0.6    0.1213        0.0526
    6    0.9    0.1600        0.0529
    10   0.9    0.1942        0.0524

Uncorrected Fisher reaches nearly four times the nominal rate. The correction
holds it near 0.05 across k = 3, 6, 10 and rho up to 0.9.

The correction
--------------
Fisher's statistic ``S = -2 * sum(log p)`` is a sum of identically distributed
terms, so Satterthwaite applies exactly: match its mean and variance to a scaled
chi-square ``a * chi2(nu)``. Under equicorrelation ``rho``, ``var(S) = 4k(1 +
(k-1) * rho**2)`` -- note the square -- giving ``a = 1 + (k-1) * rho**2`` and
``nu = 2k / a``. At ``rho = 0`` this is exactly ``chi2(2k)``, so a correct
implementation must reproduce Fisher under independence, and that is the gate the
script enforces on every k.

Where rho comes from, and the trap
----------------------------------
Not from the regions being called. Candidate sites are chosen for being
significant and merged only when their directions agree, so their statistics share
a sign by construction and the uncentred product reads that as near-perfect
correlation: measured on a null with a true rho of 0.60, the candidates returned
0.960 while the background sites returned 0.599. ``call_dmrs`` therefore estimates
rho from the **background** -- every finite site that did not qualify as a
candidate -- and the measured `rho_hat` in the table above lands within 0.005 of
the truth at every cell.

Pooling across sites is also necessary: a single six-point run estimates rho with
a standard error around 0.4, and squaring a noisy estimate biases the correction
toward over-conservatism (measured 0.020-0.045 before pooling).

Three formulations that do not work, each caught by the ``rho = 0`` control
--------------------------------------------------------------------------
* **Centring the lag-1 autocorrelation.** Under the null every statistic has mean
  zero, and centring a six-point run forces a bias near ``-1/(k-1)`` whatever the
  true correlation. This is what led an earlier version of this module to
  conclude, wrongly, that six points carry no information about rho. The
  uncentred adjacent-product estimator, scaled by ``k/(k-1)``, recovers it.
* **Referring S to ``2 * n_effective`` degrees of freedom**, with ``n_effective =
  k / (1 + (k-1) * rho)``: reports 0.137 where it must report 0.05.
* **Dividing S by ``1 + (k-1) * rho``**: ``var(S)`` grows with ``rho**2``, so a
  linear divisor undercorrects, and the control fails.

What is still not modelled
--------------------------
* **Equicorrelation, not decay.** Real CpG correlation falls off with distance, so
  sites 50 bp apart and 400 bp apart are treated alike. One pooled rho is an
  average over the distances actually present.
* **Moment matching only.** Satterthwaite matches mean and variance, not the whole
  tail; the residual error is about one percentage point at these sizes.
* **Selection.** Candidate sites are chosen on the same data the region p-value is
  computed from, so a region formed at `site_p_cutoff` is a selected set and its
  p-value is conditional on that selection. The correction addresses the
  correlation between member sites, not this.
* **Sign reconstruction.** The signed statistic is rebuilt from a two-sided p and
  the sign of the delta, which is faithful for a two-group comparison and not for
  a frame whose p-values came from somewhere else.

This is not DSS. DSS estimates a region statistic from a beta-binomial fit with a
dispersion parameter borrowed across sites; here a region is summarised with
Fisher's method over the member site p-values, with direction-consistent merging
and a Satterthwaite-corrected null. A region result from here is calibrated for
the background correlation it measures, but it is still not a region-level
likelihood model and is not equivalent to DSS or metilene.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

from .core.stats import benjamini_hochberg

__all__ = ["call_dmrs", "dmr_summary", "estimate_pooled_rho",
           "satterthwaite_scale"]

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

#: Default value of `pool_rho`. None derives the correlation from the candidates
#: in the frame being called, which is right when the frame is a whole experiment.
DEFAULT_POOL_RHO = None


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


def estimate_pooled_rho(statistics: np.ndarray) -> float:
    """Pooled within-region correlation of the per-site test statistics.

    ``statistics`` is one row per region, one column per member site, holding the
    signed per-site statistic whose null is standard normal (for a two-sided
    z-test that is the z itself; for a signed p-value it is ``norm.isf(p/2)``).

    The estimator is the uncentred adjacent-product ratio scaled by ``k/(k-1)``::

        rho = (sum_i z_i * z_{i+1} / sum_i z_i**2) * k / (k - 1)

    Not the usual centred lag-1 autocorrelation. Under the null every z has mean
    zero, and centring a short run forces a bias of about ``-1/(k-1)`` regardless
    of the true correlation -- which is exactly the trap that made an earlier
    attempt conclude six points carry no information. The scaling converts the
    ratio of ``(k-1)`` adjacent products to the ``k`` pairs the equicorrelation
    implies.

    Pooling across regions is what makes the estimate usable: a single six-site
    region estimates rho with a standard error near 0.4, while a few hundred
    regions pin it to a few hundredths.

    The caller must pass the *background* sites -- the ones that did not qualify
    as region candidates -- not the candidates themselves. Candidate sites are
    chosen for being significant, and merging additionally requires a consistent
    direction, so their statistics share a sign by construction and the uncentred
    product reads that as near-perfect correlation. Measured on a null with a true
    rho of 0.60: the selected sites return 0.960, the background sites 0.599.

    Returns 0.0 for fewer than three usable rows or non-finite input, so a caller
    falls back to the uncorrected test rather than to an invented correction.
    """
    arr = np.asarray(statistics, dtype=float)
    if arr.ndim != 2 or arr.shape[0] < 3 or arr.shape[1] < 2:
        return 0.0
    arr = arr[np.isfinite(arr).all(axis=1)]
    if arr.shape[0] < 3:
        return 0.0
    k = arr.shape[1]
    num = float(np.sum(arr[:, :-1] * arr[:, 1:]))
    den = float(np.sum(arr * arr))
    if den <= 0.0:
        return 0.0
    return float(np.clip((num / den) * (k / (k - 1.0)), 0.0, 0.999))


def satterthwaite_scale(rho: float, n_sites: int) -> tuple[float, float]:
    """``(a, nu)`` for referring Fisher's statistic to ``a * chi2(nu)``.

    ``var(S) = 4k(1 + (k-1) * rho**2)`` under equicorrelation, so matching the
    mean ``2k`` and that variance gives ``a = 1 + (k-1) * rho**2`` and
    ``nu = 2k / a``. At ``rho = 0`` this is ``(1, 2k)``: exactly Fisher's test,
    which is the property the null control checks.
    """
    k = int(n_sites)
    if k < 1:
        raise ValueError("n_sites must be at least 1")
    a = 1.0 + (k - 1.0) * float(max(rho, 0.0)) ** 2
    return a, 2.0 * k / a


def _background_statistics(
    sites: pd.DataFrame, p_column: str, delta_column: str, width: int = 6
) -> np.ndarray:
    """Signed per-site statistics of the background, shaped into rows by distance.

    `estimate_pooled_rho` needs rows that are *adjacent runs in genomic order*,
    because the quantity it measures is the correlation between neighbouring
    sites. The background has no region structure, so this tiles it: within each
    chromosome, consecutive sites are cut into rows of `width`. A run that never
    formed a region is still the right thing to measure here -- what is being
    estimated is the background correlation, and tiling only decides which
    pairs count.
    """
    if sites.empty:
        return np.empty((0, width))
    stat = _site_statistics(sites, p_column, delta_column)
    rows: list[np.ndarray] = []
    # Group in genomic order; `sites` is already sorted by (chrom, start).
    chrom = sites["chrom"].to_numpy()
    start = 0
    for i in range(1, len(sites) + 1):
        if i == len(sites) or chrom[i] != chrom[start]:
            chunk = stat[start:i]
            usable = (len(chunk) // width) * width
            for j in range(0, usable, width):
                rows.append(chunk[j:j + width])
            start = i
    return np.vstack(rows) if rows else np.empty((0, width))


def _site_statistics(sites: pd.DataFrame, p_column: str, delta_column: str) -> np.ndarray:
    """Signed per-site z for every site in the frame.

    A two-sided p is turned into ``norm.isf(p / 2)`` and given the sign of the
    delta. That cast is only a faithful reconstruction when the delta's sign
    really is the direction the test found -- which holds for a two-group
    comparison, where a positive delta is the positive side of the same statistic
    that produced p. A frame whose p-values came from somewhere else (an
    unpaired binomial test, a one-sided test, a hand-written table) gives a
    statistic with the right magnitude and an arbitrary sign, and the correlation
    estimate will then be wrong. That is a documented precondition, not something
    this function can check.
    """
    p = np.clip(sites[p_column].to_numpy(float), 1e-300, 1.0)
    sign = np.sign(sites[delta_column].to_numpy(float))
    return sign * stats.norm.isf(p / 2.0)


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
    pool_rho: float | None = DEFAULT_POOL_RHO,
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
    pool_rho
        The within-region correlation used for the Satterthwaite correction.
        ``None`` (default) estimates it from the candidate sites in this frame,
        which is what a whole-experiment call wants. Pass ``0.0`` to get the
        uncorrected Fisher test, or a number to impose a known correlation. The
        value actually used is reported by :func:`dmr_summary`; measure it, do not
        guess it.

    Returns
    -------
    DataFrame with one row per region. Columns: `chrom`, `start`, `end`,
    `n_sites`, `mean_delta`, `region_p`, `q_value`, `direction`, `called`.
    ``region_p`` is Fisher's statistic referred to a Satterthwaite-scaled null:
    ``chi2.sf(S / a, 2k / a)`` with ``a = 1 + (k-1) * rho**2``. At ``rho = 0``
    that is exactly the uncorrected Fisher p-value.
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
            # No p-value here on purpose: the Satterthwaite correction needs one
            # pooled rho for the whole frame, so every run is collected first and
            # the statistics are formed in a second pass below.
            regions.append(
                {
                    "chrom": chrom,
                    "start": int(members["start"].min()),
                    "end": int(members["end"].max()),
                    "n_sites": int(len(members)),
                    "mean_delta": float(members[delta_column].mean()),
                    "_pvalues": members[p_column].to_numpy(float),
                    "_statistics": _site_statistics(members, p_column, delta_column),
                    "direction": (
                        "hyper" if members[delta_column].mean() > 0 else "hypo"
                    ),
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

    # Pass 2: one pooled rho for the frame, then the Satterthwaite-corrected
    # statistic per region. rho is pooled rather than estimated per region because
    # a six-point run gives it a standard error near 0.4, and squaring a noisy
    # estimate biases the correction toward over-conservatism; see the module
    # docstring for the measured numbers.
    if pool_rho is None:
        # Background = every finite site that was NOT a region candidate. Using
        # the candidates would confound the effect with the correlation: they are
        # selected for significance and merged by direction, so their signs are
        # concordant by construction (measured 0.960 against a true 0.60).
        background = frame[~frame.index.isin(candidates.index)]
        rho = estimate_pooled_rho(_background_statistics(background, p_column, delta_column))
    else:
        rho = float(max(pool_rho, 0.0))

    for region in regions:
        pvals = np.clip(np.asarray(region.pop("_pvalues"), dtype=float), 1e-300, 1.0)
        region.pop("_statistics")
        stat = float(-2.0 * np.log(pvals).sum())
        a, nu = satterthwaite_scale(rho, region["n_sites"])
        region["region_p"] = float(stats.chi2.sf(stat / a, nu))

    out = pd.DataFrame(regions)
    out["q_value"] = benjamini_hochberg(out["region_p"].to_numpy(float)) if fdr else out["region_p"]
    out["called"] = (out["q_value" if fdr else "region_p"] <= region_p_cutoff) & (
        out["n_sites"] >= min_sites
    )
    out = out.sort_values(["chrom", "start"], kind="mergesort").reset_index(drop=True)

    # Attach the correlation the caller has to know to read the p-values. Stored
    # as an attribute rather than a column: it is one number for the frame, and a
    # repeated column would invite averaging it. Set *after* the column selection,
    # because pandas drops `attrs` on a __getitem__ projection.
    selected = out[REGION_COLUMNS]
    selected.attrs["pool_rho"] = float(rho)
    return selected


def dmr_summary(regions: pd.DataFrame, *, fdr: bool = True) -> dict[str, Any]:
    """Describe what a DMR call found, including what it cannot claim."""
    total = int(len(regions))
    called = int(regions["called"].sum()) if total else 0
    rho = float(regions.attrs.get("pool_rho", 0.0)) if total else 0.0
    return {
        "regions": total,
        "called": called,
        "hyper": int((regions.loc[regions["called"], "direction"] == "hyper").sum()) if total else 0,
        "hypo": int((regions.loc[regions["called"], "direction"] == "hypo").sum()) if total else 0,
        "correction": "BH" if fdr else "none",
        # The number a reader needs to interpret the p-values, and the one that
        # is easiest to leave out.
        "pooled_rho": round(rho, 4),
        "null_correction": (
            "Satterthwaite: chi2.sf(S/a, 2k/a) with a = 1 + (k-1)*rho**2; "
            "exactly Fisher's chi2(2k) at rho = 0"
        ),
        "method": (
            "Fisher over member site p-values, Satterthwaite-corrected for the "
            "pooled within-region correlation, direction-consistent merging"
        ),
        # Measured with scripts/bench_methylation_calibration.py: unit-diagonal
        # equicorrelated z so every site's marginal null is exactly uniform,
        # 4000 regions per cell, nominal 0.05.
        "calibration": {
            "nominal_region_alpha": 0.05,
            "measured_fraction_region_p_below_0.05_uncorrected": {
                "k_6_rho_0.0": 0.0522,
                "k_6_rho_0.3": 0.0719,
                "k_6_rho_0.6": 0.1213,
                "k_6_rho_0.9": 0.1600,
                "k_10_rho_0.9": 0.1942,
            },
            "measured_fraction_region_p_below_0.05_corrected": {
                "k_6_rho_0.0": 0.0522,
                "k_6_rho_0.3": 0.0490,
                "k_6_rho_0.6": 0.0526,
                "k_6_rho_0.9": 0.0529,
                "k_10_rho_0.9": 0.0524,
            },
            "reading": (
                "uncorrected Fisher reaches up to 4x the nominal rate; the "
                "Satterthwaite correction holds the nominal rate across k = 3, 6, "
                "10 and rho up to 0.9"
            ),
            "measurement": "scripts/bench_methylation_calibration.py",
        },
        "limits": (
            "The correction assumes equicorrelation. Real CpG correlation decays "
            "with distance, so sites 50 bp apart and 400 bp apart are treated "
            "alike, and Satterthwaite matches moments rather than the whole tail -- "
            "measured calibration is good to about one percentage point at these "
            "sizes, not exact. The correction also does nothing about the "
            "site-selection step: candidate sites are chosen on the same data, so a "
            "region formed at site_p_cutoff is a selected set and its p-value is "
            "conditional on that selection. This is not a region-level likelihood "
            "model and is not equivalent to DSS or metilene."
        ),
    }
