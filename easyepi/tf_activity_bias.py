"""GC-stratified correction for TF activity estimates.

Why this exists
---------------
`estimate_tf_activity` fits decoupler ULM to whatever measurement matrix it is
given. When that matrix is accessibility, a TF's score partly reflects the GC
content of its target features rather than anything about the TF: GC-rich regions
are systematically more accessible, so a TF whose motifs sit in GC-rich features
looks active regardless of binding.

The correction belongs at the *feature* level, not the TF level. Each feature gets
an expected value from its GC stratum, the deviation is taken there, and only then
is a TF score formed from its targets. Correcting after aggregation would compare
TF scores against a null that never saw GC.

This is not chromVAR. chromVAR permutes motif assignment across peaks and builds a
bias-corrected z-score from those permutations. The correction here is a
stratification of measured features, which controls GC composition but not motif
redundancy, and it claims no equivalence.
"""
from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from easyepi.core.stats import benjamini_hochberg


def assign_gc_bins(gc_by_feature: pd.Series, n_bins: int = 5) -> pd.Series:
    """Assign each feature to a GC quantile bin.

    Quantile bins rather than fixed edges: fixed edges leave bins empty whenever
    the feature GC distribution is narrow, which is the common case for a peak set.
    Rank ties are broken deterministically so every feature lands in exactly one bin.
    """
    if n_bins < 2:
        raise ValueError("n_bins must be at least 2")
    if gc_by_feature.empty:
        raise ValueError("gc_by_feature must not be empty")
    values = gc_by_feature.to_numpy(dtype=float)
    if not np.isfinite(values).all():
        raise ValueError("gc_by_feature contains non-finite values")
    ranks = pd.Series(values).rank(method="first").to_numpy()
    edges = np.linspace(0, len(ranks), n_bins + 1)
    labels = np.clip(np.searchsorted(edges, ranks, side="right") - 1, 0, n_bins - 1)
    return pd.Series(labels.astype(int), index=gc_by_feature.index, name="gc_bin")


def gc_deviation_matrix(
    matrix: pd.DataFrame,
    gc_by_feature: pd.Series,
    n_bins: int = 5,
    min_stratum: int = 5,
) -> pd.DataFrame:
    """Observed minus GC-stratum expectation, computed per feature.

    ``matrix`` is features x samples. For each feature the expectation is the mean
    of the *other* features in its GC bin, for that sample. A feature whose bin has
    fewer than ``min_stratum`` other members gets ``NaN``: a one-sample "expected"
    value would make the deviation identically zero and read as "no bias", which is
    the opposite of what the data says.
    """
    if matrix.empty:
        raise ValueError("matrix must not be empty")
    missing = set(matrix.index.astype(str)) - set(gc_by_feature.index.astype(str))
    if missing:
        sample = sorted(missing)[:5]
        raise ValueError(
            f"{len(missing)} feature(s) in the matrix have no GC value, e.g. {sample}. "
            "The GC map must cover every measured feature."
        )
    gc = gc_by_feature.astype(float)
    bins = assign_gc_bins(gc, n_bins=n_bins)

    observed = matrix.to_numpy(dtype=float)
    expected = np.full_like(observed, np.nan)
    bin_values = bins.to_numpy(dtype=int)
    for b in range(n_bins):
        rows = np.flatnonzero(bin_values == b)
        if rows.size < min_stratum + 1:
            continue
        # Leave-one-out mean: sum of the bin minus the feature itself, over n-1.
        block = observed[rows, :]
        total = block.sum(axis=0, keepdims=True)
        expected[rows, :] = (total - block) / (rows.size - 1)
    return pd.DataFrame(observed - expected, index=matrix.index, columns=matrix.columns)


def corrected_tf_activity(
    matrix: pd.DataFrame,
    network: pd.DataFrame,
    gc_by_feature: pd.Series,
    n_bins: int = 5,
    min_targets: int = 5,
    min_stratum: int = 5,
) -> dict[str, Any]:
    """Run ULM on GC-corrected features and report both the raw and corrected score.

    ``matrix`` is features x samples (normalized accessibility or expression).
    ``network`` is source/target/weight, the same table `estimate_tf_activity` takes.
    Returns ``{"raw": frame, "corrected": frame, "n_features_used": int,
    "features_without_expectation": int}`` so a caller can see how much of the matrix
    the correction actually covered rather than assuming it covered all of it.
    """
    from easyepi.activity import estimate_tf_activity

    deviation = gc_deviation_matrix(
        matrix, gc_by_feature, n_bins=n_bins, min_stratum=min_stratum
    )
    usable = deviation.dropna(how="any")
    dropped = int(len(deviation) - len(usable))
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
        "features_without_expectation": dropped,
    }
