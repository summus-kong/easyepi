"""The GC-stratified correction: what it removes, and what it cannot.

These tests assert the claim stratification actually supports, not an idealised
version of it. Two limits are tested explicitly because they are easy to forget:

* quantile bins still contain a range of GC values, so only the between-bin
  component is removed;
* a large outlier raises its own bin's mean, so a spike leaks into its neighbours.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from easyepi.tf_activity_bias import (
    assign_gc_bins,
    corrected_tf_activity,
    gc_deviation_matrix,
)


def _gc(n: int, seed: int = 0) -> pd.Series:
    rng = np.random.default_rng(seed)
    return pd.Series(rng.uniform(0.3, 0.7, n), index=[f"p{i}" for i in range(n)])


def test_bins_cover_every_feature_exactly_once():
    """Quantile bins must partition, not overlap or drop features."""
    gc = _gc(100)
    bins = assign_gc_bins(gc, n_bins=5)
    assert len(bins) == len(gc)
    assert set(bins.index) == set(gc.index)
    assert bins.between(0, 4).all()


def test_bins_are_ordered_by_gc():
    """A higher GC feature must never land in a lower bin."""
    gc = pd.Series([0.1, 0.2, 0.3, 0.4, 0.5, 0.6], index=list("abcdef"))
    bins = assign_gc_bins(gc, n_bins=3)
    by_gc = bins.reindex(gc.sort_values().index)
    assert by_gc.is_monotonic_increasing


def test_bins_handle_ties_deterministically():
    """Repeated GC values must still produce a stable partition."""
    gc = pd.Series([0.5] * 10, index=[f"p{i}" for i in range(10)])
    assert assign_gc_bins(gc, n_bins=2).equals(assign_gc_bins(gc, n_bins=2))
    assert len(assign_gc_bins(gc, n_bins=2)) == 10


def test_deviation_removes_most_of_the_gc_signal():
    """Deviation must carry far less GC than the raw value did.

    Only the between-bin component is removable, so this asserts a large
    reduction rather than equality with zero.
    """
    gc = _gc(500, seed=1)
    value = 10.0 * gc.to_numpy()
    matrix = pd.DataFrame({"s1": value, "s2": value}, index=gc.index)
    dev = gc_deviation_matrix(matrix, gc, n_bins=10, min_stratum=5)

    raw_corr = np.corrcoef(gc.to_numpy(), value)[0, 1]
    dev_corr = np.corrcoef(gc.to_numpy(), dev["s1"].to_numpy())[0, 1]
    raw_sd = value.std()
    dev_sd = dev["s1"].std()

    assert raw_corr > 0.99, "the fixture is GC-driven to begin with"
    assert abs(dev_corr) < 0.5, f"residual GC correlation {dev_corr:.3f} is too high"
    assert dev_sd < 0.25 * raw_sd, f"residual spread {dev_sd:.3f} vs raw {raw_sd:.3f}"


def test_within_bin_gc_variation_is_NOT_removed():
    """Stratification cannot remove GC variation inside a bin.

    Pinned because it is the main limitation: a caller who assumes the correction
    is complete will misread the residual.
    """
    gc = _gc(200, seed=7)
    value = 10.0 * gc.to_numpy()
    matrix = pd.DataFrame({"s1": value}, index=gc.index)
    dev = gc_deviation_matrix(matrix, gc, n_bins=2, min_stratum=5)
    # Two coarse bins leave plenty of within-bin GC spread, so residuals stay non-zero.
    assert dev["s1"].abs().max() > 0.1


def test_spike_survives_and_leaks_into_its_bin():
    """A real spike must remain visible, but it also pulls its bin's expectation."""
    gc = _gc(120, seed=2)
    base = 10.0 * gc.to_numpy()
    matrix = pd.DataFrame({"s1": base, "s2": base}, index=gc.index)
    bins = assign_gc_bins(gc, n_bins=5)
    peak = bins[bins == 0].index[0]
    matrix.loc[peak, "s2"] += 100.0
    dev = gc_deviation_matrix(matrix, gc, n_bins=5, min_stratum=5)

    in_bin0 = [i for i in bins[bins == 0].index if i != peak]
    other = [i for i in dev.index if i not in bins[bins == 0].index]

    # The spike stands out by far the most.
    assert dev.loc[peak, "s2"] > 50
    # Its neighbours are pulled negative: documented leakage, not a bug.
    assert dev.loc[in_bin0, "s2"].mean() < -1.0
    # Bins that hold no spike are untouched in s1.
    assert dev.loc[other, "s1"].abs().max() < dev.loc[peak, "s2"] / 10.0


def test_thin_stratum_yields_nan_not_zero():
    """A bin with too few donors must be NaN, never a fake zero deviation.

    Reporting 0.0 would read as "no bias present", a claim the data cannot support
    when the stratum has one member.
    """
    gc = pd.Series([0.30, 0.31, 0.80, 0.81, 0.82], index=list("abcde"))
    matrix = pd.DataFrame({"s1": [1.0, 2.0, 3.0, 4.0, 5.0]}, index=gc.index)
    dev = gc_deviation_matrix(matrix, gc, n_bins=2, min_stratum=5)
    assert dev["s1"].isna().all(), "no bin reaches 6 members, so nothing is estimable"


def test_missing_gc_coverage_raises():
    """A partial GC map must fail loudly; a silent drop changes the expectation."""
    gc = _gc(10)
    matrix = pd.DataFrame({"s1": np.arange(10.0)}, index=gc.index)
    with pytest.raises(ValueError, match="no GC value"):
        gc_deviation_matrix(matrix, gc.drop(gc.index[0]))


def test_corrected_activity_reports_coverage():
    """The caller must be able to see how much of the matrix was corrected."""
    rng = np.random.default_rng(3)
    n = 80
    gc = _gc(n, seed=4)
    matrix = pd.DataFrame(
        {"s1": 10 * gc.to_numpy() + rng.normal(0, 0.1, n),
         "s2": 10 * gc.to_numpy() + rng.normal(0, 0.1, n)},
        index=gc.index,
    )
    network = pd.DataFrame(
        {"source": ["TF1"] * 10 + ["TF2"] * 10,
         "target": list(gc.index[:10]) + list(gc.index[10:20]),
         "weight": [1.0] * 20}
    )
    out = corrected_tf_activity(matrix, network, gc, n_bins=5, min_targets=3)
    assert set(out) == {
        "raw", "corrected", "n_features_used", "features_without_expectation"
    }
    assert out["n_features_used"] + out["features_without_expectation"] == n
    assert not out["raw"].empty
