"""What the methylation comparison weights, and what it can conclude.

The defect these tests pin was measured, not guessed: with three replicates per
group a two-sided exact rank test bottoms out at p=0.1, so the previous
implementation could not return a significant site however clean the separation.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from easyepi.methylation import differential_methylation, methylation_design_limits


def _table(betas, cov=(100.0,)):
    """One site per entry of `betas`, same coordinates, one coverage value."""
    n = len(betas)
    covs = list(cov) * n if len(cov) == 1 else list(cov)
    return pd.DataFrame(
        {
            "chrom": ["chr1"] * n,
            "start": list(range(0, 100 * n, 100)),
            "end": list(range(50, 100 * n, 100)),
            "beta": [float(b) for b in betas],
            "coverage": [float(c) for c in covs],
        }
    )


def test_three_per_group_can_now_reach_significance():
    """The old rank test could not; the logit Welch t can.

    Six sites, three replicates each, perfectly separated. On the previous
    implementation every p-value was >= 0.1 by construction.
    """
    frames, ids, groups = [], [], []
    for i, beta in enumerate([0.05, 0.06, 0.04]):
        frames.append(_table([beta]))
        ids.append(f"a{i}")
        groups.append("ctrl")
    for i, beta in enumerate([0.95, 0.94, 0.96]):
        frames.append(_table([beta]))
        ids.append(f"b{i}")
        groups.append("case")

    out = differential_methylation(frames, ids, groups)
    assert len(out) == 1
    assert out.loc[0, "pvalue"] is not np.nan
    # Perfect separation at n=3 with zero within-group spread is the degenerate
    # case, which this implementation reports as p=0 with a design note.
    assert out.loc[0, "pvalue"] < 0.05


def test_rank_test_floor_is_reported():
    """The design limit must be computable and must name the 3v3 problem."""
    limits = methylation_design_limits(3, 3)
    assert limits["rank_test_min_p"] == 0.1
    assert limits["rank_test_reaches_0.05"] is False

    assert methylation_design_limits(4, 4)["rank_test_reaches_0.05"] is True


def test_coverage_weighting_changes_the_mean():
    """A deep site must outweigh a shallow one.

    Two replicates: 0.90 at 200x and 0.10 at 1x. The weighted mean sits near the
    deep value; the unweighted mean would be 0.5.
    """
    frames = [
        _table([0.90], cov=(200.0,)),
        _table([0.10], cov=(1.0,)),
        _table([0.10], cov=(200.0,)),
        _table([0.10], cov=(200.0,)),
    ]
    ids = ["a0", "a1", "b0", "b1"]
    groups = ["ctrl", "ctrl", "case", "case"]

    out = differential_methylation(frames, ids, groups)
    mean_ctrl = float(out.loc[0, "mean_beta_group1"])
    assert mean_ctrl > 0.5, f"coverage was not used as a weight ({mean_ctrl})"


def test_zero_coverage_is_dropped_not_counted():
    """A beta from no reads is not evidence and must not enter the mean."""
    frames = [
        _table([0.90], cov=(100.0,)),
        _table([0.90], cov=(100.0,)),
        _table([0.50], cov=(0.0,)),
        _table([0.10], cov=(100.0,)),
        _table([0.10], cov=(100.0,)),
    ]
    ids = ["a0", "a1", "a2", "b0", "b1"]
    groups = ["ctrl", "ctrl", "ctrl", "case", "case"]

    out = differential_methylation(frames, ids, groups, min_coverage=0)
    assert int(out.loc[0, "n1"]) == 2, "zero-coverage replicate should be excluded"


def test_boundary_betas_stay_finite():
    """beta=0 and beta=1 must not produce inf or nan through the logit."""
    frames = [
        _table([0.0]),
        _table([0.0]),
        _table([1.0]),
        _table([1.0]),
    ]
    ids = ["a0", "a1", "b0", "b1"]
    groups = ["ctrl", "ctrl", "case", "case"]

    out = differential_methylation(frames, ids, groups)
    assert np.isfinite(out.loc[0, "mean_beta_group1"])
    assert np.isfinite(out.loc[0, "mean_beta_group2"])
    assert out.loc[0, "mean_beta_group1"] < 0.01
    assert out.loc[0, "mean_beta_group2"] > 0.99


def test_single_replicate_per_group_is_refused():
    """One per group cannot estimate a variance; refuse rather than pretend."""
    frames = [_table([0.1]), _table([0.9])]
    try:
        differential_methylation(frames, ["a", "b"], ["ctrl", "case"])
    except Exception as exc:  # noqa: BLE001 - the message is the assertion
        assert "replicate" in str(exc).lower()
    else:
        raise AssertionError("a 1v1 design must not be accepted")


def test_delta_beta_is_on_the_beta_scale():
    """Reported delta must be invertible back to a methylation difference."""
    frames = [
        _table([0.20]),
        _table([0.21]),
        _table([0.22]),
        _table([0.80]),
        _table([0.81]),
        _table([0.79]),
    ]
    ids = ["a0", "a1", "a2", "b0", "b1", "b2"]
    groups = ["ctrl", "ctrl", "ctrl", "case", "case", "case"]

    out = differential_methylation(frames, ids, groups)
    delta = float(out.loc[0, "delta_beta"])
    assert 0.5 < delta < 0.7, delta
