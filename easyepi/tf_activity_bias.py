"""Stratified expectation for feature-level bias correction.

Why this exists
---------------
`estimate_tf_activity` takes a features x samples matrix and a regulatory
network. If accessibility correlates with GC content, GC-rich features
contribute more signal than GC-poor ones *for reasons unrelated to the TF*, and
the resulting activity score partly measures sequence composition. Removing that
component before the TF score is formed is the whole point of this module.

What it does, precisely
-----------------------
For each feature, the expectation is the mean of the *other* features in its
stratum, for that sample. The corrected value is observed minus expectation.

Two consequences are inherent to stratification and are not bugs. They are
pinned by tests so nobody mistakes them for correctness:

1. Only *between-stratum* variation is removed. Two features in the same stratum
   keep their difference, whatever the underlying driver.
2. A feature far from its stratum mean raises that stratum's mean, so its
   neighbours are pushed the other way. A single 100x spike moves its whole bin.

Multi-dimensional strata and the sample-size trap
-------------------------------------------------
Stratifying on k dimensions with b bins each gives b**k strata. At b=5 and k=3
that is 125 strata, and a 500-feature set puts four features in each -- too few
to estimate a mean, and the correction silently becomes noise. `choose_n_bins`
therefore shrinks the bin count until each stratum can hold `min_stratum` members,
and `deviation_matrix` reports how many features ended up without an expectation
instead of quietly zeroing them.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

__all__ = [
    "assign_strata",
    "choose_n_bins",
    "deviation_matrix",
    "gc_deviation_matrix",
    "stratified_corrected_activity",
]


def choose_n_bins(n_features: int, n_dimensions: int, min_stratum: int = 5) -> int:
    """Largest bin count whose strata still hold ``min_stratum`` members.

    Solved as b**k <= n / min_stratum, so the answer depends on how many
    dimensions are being stratified, not on a hardcoded preference. When even
    b=2 is too fine, 2 is returned anyway and the caller is expected to report
    the shortage -- forcing b=1 would silently disable stratification.
    """
    if n_dimensions < 1:
        raise ValueError("n_dimensions must be at least 1")
    if min_stratum < 1:
        raise ValueError("min_stratum must be at least 1")
    budget = n_features / float(min_stratum)
    if budget <= 0:
        return 2
    b = int(np.floor(budget ** (1.0 / n_dimensions)))
    return max(2, min(b, 20))


def assign_strata(
    features: pd.DataFrame,
    n_bins: int = 5,
    min_stratum: int = 5,
) -> pd.Series:
    """Assign each feature row to a stratum, keyed by every column given.

    ``features`` must be a frame whose index identifies features and whose columns
    are the quantities to control for (typically GC fraction, width, accessibility).
    Quantile bins are used rather than fixed edges: fixed edges leave bins empty
    whenever a feature set has a narrow spread, which is the normal case for peaks.

    The returned key is a string so an empty stratum and a zero-valued one cannot
    be confused.
    """
    if features.empty:
        raise ValueError("features must not be empty")
    if n_bins < 2:
        raise ValueError("n_bins must be at least 2")
    values = features.to_numpy(dtype=float)
    if not np.isfinite(values).all():
        raise ValueError("features contains non-finite values")

    keys = np.empty((len(features), values.shape[1]), dtype=int)
    for j in range(values.shape[1]):
        ranks = pd.Series(values[:, j]).rank(method="first").to_numpy()
        edges = np.linspace(0, len(ranks), n_bins + 1)
        keys[:, j] = np.clip(
            np.searchsorted(edges, ranks, side="right") - 1, 0, n_bins - 1
        )

    joined = ["|".join(str(int(v)) for v in row) for row in keys]
    return pd.Series(joined, index=features.index, name="stratum")


def deviation_matrix(
    matrix: pd.DataFrame,
    strata: pd.Series,
    min_stratum: int = 5,
) -> pd.DataFrame:
    """Observed minus leave-one-out stratum mean, computed per feature.

    ``matrix`` is features x samples. A feature whose stratum has fewer than
    ``min_stratum`` other members gets ``NaN``: a one-member "expected" value
    would make the deviation identically zero and read as "no bias", which is the
    opposite of what an unestimable stratum means.
    """
    if matrix.empty:
        raise ValueError("matrix must not be empty")
    missing = set(map(str, matrix.index)) - set(map(str, strata.index))
    if missing:
        sample = sorted(missing)[:5]
        raise ValueError(
            f"{len(missing)} feature(s) in the matrix have no stratum, e.g. {sample}. "
            "The stratum map must cover every measured feature."
        )

    lookup = {str(k): s for k, s in strata.items()}
    keys = np.array([lookup[str(f)] for f in matrix.index])

    observed = matrix.to_numpy(dtype=float)
    expected = np.full_like(observed, np.nan)
    for key in np.unique(keys):
        rows = np.flatnonzero(keys == key)
        if rows.size < min_stratum + 1:
            continue
        block = observed[rows, :]
        total = block.sum(axis=0, keepdims=True)
        expected[rows, :] = (total - block) / (rows.size - 1)
    return pd.DataFrame(observed - expected, index=matrix.index, columns=matrix.columns)


def gc_deviation_matrix(
    matrix: pd.DataFrame,
    gc_by_feature: pd.Series,
    n_bins: int = 5,
    min_stratum: int = 5,
) -> pd.DataFrame:
    """GC-only correction, kept as the single-dimension case.

    Retained because it is what 0.8.1 shipped and tested; callers that only have
    GC content should not have to build a frame.
    """
    frame = pd.DataFrame({"gc": gc_by_feature.astype(float)})
    return deviation_matrix(
        matrix,
        assign_strata(frame, n_bins=n_bins, min_stratum=min_stratum),
        min_stratum=min_stratum,
    )


def stratified_corrected_activity(
    matrix: pd.DataFrame,
    network: pd.DataFrame,
    features: pd.DataFrame,
    n_bins: int | None = None,
    min_targets: int = 5,
    min_stratum: int = 5,
) -> dict:
    """Run ULM on stratified-corrected features, reporting raw and corrected scores.

    ``matrix`` is features x samples. ``network`` is source/target/weight, the same
    table `estimate_tf_activity` takes. ``features`` holds the columns to control
    for; every column given is stratified on.

    ``n_bins`` defaults to `choose_n_bins`, which shrinks as more dimensions are
    controlled so strata do not become too thin to estimate. Passing it explicitly
    overrides that, and the coverage numbers in the result show whether the choice
    was wise.
    """
    from easyepi.activity import estimate_tf_activity

    n_dimensions = features.shape[1]
    if n_bins is None:
        n_bins = choose_n_bins(len(matrix), n_dimensions, min_stratum=min_stratum)

    strata = assign_strata(features, n_bins=n_bins, min_stratum=min_stratum)
    deviation = deviation_matrix(matrix, strata, min_stratum=min_stratum)
    usable = deviation.dropna(how="any")

    raw = estimate_tf_activity(matrix, network, min_targets=min_targets)
    corrected = (
        estimate_tf_activity(usable, network, min_targets=min_targets)
        if not usable.empty
        else pd.DataFrame()
    )
    return {
        "raw": raw,
        "corrected": corrected,
        "n_features_used": int(len(usable)),
        "features_without_expectation": int(len(deviation) - len(usable)),
        "n_bins": int(n_bins),
        "dimensions": list(map(str, features.columns)),
        "n_strata": int(strata.nunique()),
    }
