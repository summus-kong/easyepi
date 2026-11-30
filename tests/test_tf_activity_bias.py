"""The stratified correction: what it removes, and what it cannot.

These tests assert the claim stratification makes -- and the two things it does
*not* do, so nobody mistakes a limitation for a bug later.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from easyepi.tf_activity_bias import (
    assign_strata,
    choose_n_bins,
    deviation_matrix,
    gc_deviation_matrix,
    stratified_corrected_activity,
)


def _gc_matrix(n=200, seed=0):
    """Features whose values are a pure function of GC."""
    rng = np.random.default_rng(seed)
    gc = rng.uniform(0.3, 0.7, n)
    values = gc[:, None] * 100.0 + 10.0
    matrix = pd.DataFrame(
        np.repeat(values, 3, axis=1) + rng.normal(0, 0.01, (n, 3)),
        index=[f"f{i}" for i in range(n)],
        columns=["s1", "s2", "s3"],
    )
    return matrix, pd.Series(gc, index=matrix.index)


def test_choose_n_bins_shrinks_with_dimensions():
    """More dimensions must mean fewer bins, or strata become too thin."""
    one = choose_n_bins(500, 1, min_stratum=5)
    two = choose_n_bins(500, 2, min_stratum=5)
    three = choose_n_bins(500, 3, min_stratum=5)
    assert one > two > three
    # 500 features / 5 per stratum = 100 strata; b**3 <= 100 -> b = 4
    assert three == 4


def test_choose_n_bins_floor_is_two():
    """A tiny feature set still returns 2; forcing 1 would disable the correction."""
    assert choose_n_bins(6, 3, min_stratum=5) == 2


def test_choose_n_bins_rejects_bad_dimensions():
    with pytest.raises(ValueError):
        choose_n_bins(100, 0)
    with pytest.raises(ValueError):
        choose_n_bins(100, 1, min_stratum=0)


def test_deviation_removes_most_of_the_gc_signal():
    """On a purely GC-driven series the residual must lose correlation and spread."""
    matrix, gc = _gc_matrix()
    dev = gc_deviation_matrix(matrix, gc, n_bins=5)
    usable = dev.dropna(how="any")
    assert len(usable) > 0.9 * len(dev)

    raw_series = matrix.iloc[:, 0].reindex(usable.index)
    raw_row = raw_series.to_numpy()
    dev_row = usable.iloc[:, 0].to_numpy()
    gc_row = gc.reindex(usable.index).to_numpy()

    raw_corr = abs(np.corrcoef(raw_row, gc_row)[0, 1])
    dev_corr = abs(np.corrcoef(dev_row, gc_row)[0, 1])
    assert raw_corr > 0.9, "the fixture must be GC-driven for this test to mean anything"
    assert dev_corr < 0.5, f"residual still correlates with GC ({dev_corr:.3f})"
    assert dev_row.std() < 0.25 * raw_row.std()


def test_only_between_bin_gc_is_removed():
    """Two features in one bin keep their difference; that is what stratification means."""
    matrix = pd.DataFrame(
        {"s1": [0.0, 1.0, 2.0, 3.0, 4.0, 5.0]},
        index=[f"f{i}" for i in range(6)],
    )
    gc = pd.Series([0.30, 0.31, 0.32, 0.33, 0.34, 0.35], index=matrix.index)
    dev = gc_deviation_matrix(matrix, gc, n_bins=2, min_stratum=1)
    first_bin = dev.iloc[:3, 0].to_numpy()
    # Within-bin differences survive: max minus min is still nonzero.
    assert first_bin.max() - first_bin.min() > 0


def test_spike_raises_its_own_bin_mean():
    """A single large value pushes its bin's expectation up; this is known and pinned.

    The spike keeps a large positive deviation for itself, and every clean feature
    sharing its bin is pushed negative, because the leave-one-out mean they are
    compared against now contains the spike. That leakage is inherent to
    stratification; it is recorded here so it is never mistaken for a bug.
    """
    values = [1.0] * 12
    values[0] = 100.0
    matrix = pd.DataFrame({"s1": values}, index=[f"f{i}" for i in range(12)])
    gc = pd.Series(np.linspace(0.30, 0.35, 12), index=matrix.index)
    dev = gc_deviation_matrix(matrix, gc, n_bins=2, min_stratum=1)

    spike_bin = dev.iloc[:6, 0].to_numpy()
    spike_value = spike_bin[0]
    neighbours = spike_bin[1:]

    assert np.isfinite(spike_value) and spike_value > 50, "the spike keeps its own deviation"
    finite_neighbours = neighbours[np.isfinite(neighbours)]
    assert finite_neighbours.size > 0
    # Clean features that share the spike's bin are dragged negative. A bin of one
    # member has expectation equal to itself and yields exactly 0, which is not a
    # contradiction: nothing was estimated, so nothing was corrected.
    lifted = finite_neighbours[finite_neighbours < 0]
    assert lifted.size >= 3, f"expected the spike to drag its neighbours down, got {finite_neighbours}"
    assert np.all(lifted == np.round(lifted, 2))


def test_feature_without_stratum_is_reported_not_zeroed():
    """A stratum too thin to estimate yields NaN, never 0.0."""
    matrix = pd.DataFrame(
        {"s1": [1.0, 2.0, 3.0, 4.0]}, index=["a", "b", "c", "d"]
    )
    gc = pd.Series([0.3, 0.31, 0.32, 0.33], index=matrix.index)
    dev = gc_deviation_matrix(matrix, gc, n_bins=2, min_stratum=10)
    assert dev.isna().all().all()


def test_missing_gc_is_an_error_not_a_silent_drop():
    matrix = pd.DataFrame({"s1": [1.0, 2.0]}, index=["a", "b"])
    gc = pd.Series([0.3], index=["a"])
    with pytest.raises(ValueError, match="no GC value|no stratum"):
        gc_deviation_matrix(matrix, gc)


def test_multi_dimension_stratification_runs():
    """GC + width + accessibility must all be controllable at once."""
    rng = np.random.default_rng(1)
    n = 400
    feats = pd.DataFrame(
        {
            "gc": rng.uniform(0.3, 0.7, n),
            "width": rng.uniform(200, 2000, n),
            "accessibility": rng.uniform(0, 50, n),
        },
        index=[f"f{i}" for i in range(n)],
    )
    signal = feats["gc"].to_numpy() * 50 + feats["width"].to_numpy() * 0.01
    matrix = pd.DataFrame(
        {"s1": signal}, index=feats.index
    )
    strata = assign_strata(feats, n_bins=4, min_stratum=5)
    assert strata.nunique() > 1
    dev = deviation_matrix(matrix, strata, min_stratum=5)
    assert dev.notna().any().any()


def test_three_dimensions_shrink_bins_to_stay_estimable():
    """The default bin count must keep every dimension estimable, not blow up."""
    rng = np.random.default_rng(2)
    n = 500
    feats = pd.DataFrame(
        {
            "gc": rng.uniform(0.3, 0.7, n),
            "width": rng.uniform(200, 2000, n),
            "accessibility": rng.uniform(0, 50, n),
        },
        index=[f"f{i}" for i in range(n)],
    )
    matrix = pd.DataFrame({"s1": rng.normal(size=n)}, index=feats.index)
    # Varied weights: a constant network cannot identify ULM activity, and
    # `estimate_tf_activity` refuses it -- correctly.
    network = pd.DataFrame(
        {
            "source": ["TF1"] * n,
            "target": list(feats.index),
            "weight": rng.uniform(0.5, 1.5, n),
        }
    )

    out = stratified_corrected_activity(matrix, network, feats)
    assert out["n_bins"] == choose_n_bins(n, 3)
    assert out["dimensions"] == ["gc", "width", "accessibility"]
    # Coverage must be reported, not assumed complete.
    assert out["n_features_used"] + out["features_without_expectation"] == n
    assert out["n_features_used"] > 0
