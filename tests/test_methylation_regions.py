"""Region calling: does it merge what it should, and refuse what it should not?

The behaviours pinned here were each a decision, not an accident:
  * direction-consistent merging (DSS does this; joining opposite signs
    produces a region whose mean delta is meaningless),
  * `min_sites` because a single site is already a site-level result,
  * reporting regions that were examined but not called,
  * stating that Fisher's independence assumption is violated here.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from easyepi.methylation_regions import call_dmrs, dmr_summary


def _sites(rows):
    return pd.DataFrame(
        [
            {"chrom": c, "start": s, "end": e, "p_value": p, "delta_beta": d}
            for c, s, e, p, d in rows
        ]
    )


def test_adjacent_agreeing_sites_form_one_region():
    frame = _sites(
        [
            ("chr1", 100, 110, 0.01, 0.30),
            ("chr1", 150, 160, 0.02, 0.32),
            ("chr1", 200, 210, 0.03, 0.28),
        ]
    )
    out = call_dmrs(frame, max_gap=500, min_sites=3)
    assert len(out) == 1
    row = out.iloc[0]
    assert row["n_sites"] == 3
    assert (row["start"], row["end"]) == (100, 210)
    assert row["direction"] == "hyper"
    assert 0.25 < row["mean_delta"] < 0.35


def test_gap_breaks_the_region():
    frame = _sites(
        [
            ("chr1", 100, 110, 0.01, 0.30),
            ("chr1", 150, 160, 0.02, 0.30),
            ("chr1", 5000, 5010, 0.01, 0.30),
            ("chr1", 5050, 5060, 0.02, 0.30),
            ("chr1", 5100, 5110, 0.03, 0.30),
        ]
    )
    out = call_dmrs(frame, max_gap=500, min_sites=3)
    assert len(out) == 1, "the 2-site island must not become a region"
    assert out.iloc[0]["start"] == 5000


def test_opposite_directions_are_not_merged():
    """Joining +0.3 and -0.3 would give a region mean of zero -- a false 'no change'."""
    frame = _sites(
        [
            ("chr1", 100, 110, 0.001, 0.35),
            ("chr1", 150, 160, 0.001, 0.33),
            ("chr1", 170, 180, 0.001, -0.34),
            ("chr1", 190, 200, 0.001, -0.30),
        ]
    )
    out = call_dmrs(frame, max_gap=500, min_sites=2)
    assert len(out) == 2
    assert set(out["direction"]) == {"hyper", "hypo"}


def test_min_sites_drops_singletons():
    frame = _sites(
        [
            ("chr1", 100, 110, 0.001, 0.4),
            ("chr1", 9000, 9010, 0.001, 0.4),
        ]
    )
    assert call_dmrs(frame, max_gap=500, min_sites=3).empty


def test_non_significant_sites_are_not_candidates():
    frame = _sites(
        [
            ("chr1", 100, 110, 0.001, 0.4),
            ("chr1", 150, 160, 0.60, 0.4),
            ("chr1", 200, 210, 0.70, 0.4),
            ("chr1", 250, 260, 0.80, 0.4),
        ]
    )
    assert call_dmrs(frame, site_p_cutoff=0.05, min_sites=2).empty


def test_regions_examined_but_not_called_are_kept_and_marked():
    """A caller that silently drops weak regions cannot be audited."""
    frame = _sites(
        [
            ("chr1", 100, 110, 0.049, 0.05),
            ("chr1", 150, 160, 0.049, 0.05),
            ("chr1", 200, 210, 0.049, 0.05),
        ]
    )
    out = call_dmrs(frame, region_p_cutoff=1e-6, min_sites=3)
    assert len(out) == 1
    assert not bool(out.iloc[0]["called"])


def test_different_chromosomes_never_merge():
    frame = _sites(
        [
            ("chr1", 100, 110, 0.001, 0.4),
            ("chr1", 150, 160, 0.001, 0.4),
            ("chr2", 100, 110, 0.001, 0.4),
            ("chr2", 150, 160, 0.001, 0.4),
        ]
    )
    out = call_dmrs(frame, max_gap=500, min_sites=2)
    assert len(out) == 2
    assert set(out["chrom"]) == {"chr1", "chr2"}


def test_summary_states_the_limitation_that_remains():
    """The independence problem is corrected often enough to no longer be the headline.

    What limits remain are different and must still be stated: the correction
    assumes equicorrelation, and the candidate sites were selected on the same
    data, so a region p-value is conditional on that selection.
    """
    frame = _sites(
        [("chr1", 100 + 10 * i, 110 + 10 * i, 0.001, 0.4) for i in range(4)]
    )
    summary = dmr_summary(call_dmrs(frame, max_gap=500, min_sites=3))
    assert summary["called"] >= 0
    assert "equicorrelation" in summary["limits"]
    assert "conditional on that selection" in summary["limits"]
    assert "not equivalent to DSS" in summary["limits"]


def test_empty_input_returns_empty_frame_with_schema():
    empty = pd.DataFrame(
        columns=["chrom", "start", "end", "p_value", "delta_beta"]
    )
    out = call_dmrs(empty)
    assert out.empty
    assert list(out.columns) == [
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


def test_missing_columns_raise():
    with pytest.raises(ValueError, match="missing columns"):
        call_dmrs(pd.DataFrame({"chrom": ["chr1"], "start": [1]}))


def test_site_selection_can_use_the_adjusted_column_but_fisher_uses_raw_p():
    """The site table carries `pvalue` and `padj`; combining must not double-correct.

    Candidates are chosen on `padj` (a site-level FDR) while Fisher's method
    combines the raw `pvalue`. Both halves of that contract are checked: a site
    whose raw p is small but whose padj is not must not become a candidate, and
    the region p must equal Fisher's method applied to the raw values.
    """
    frame = pd.DataFrame(
        {
            "chrom": ["chr1"] * 3,
            "start": [100, 150, 200],
            "end": [110, 160, 210],
            "delta_beta": [0.3, 0.3, 0.3],
            "pvalue": [0.01, 0.02, 0.03],
            "padj": [0.03, 0.03, 0.40],  # the third site does not survive correction
        }
    )
    selected = call_dmrs(
        frame, p_column="pvalue", select_column="padj",
        site_p_cutoff=0.05, min_sites=2,
    )
    assert selected.iloc[0]["n_sites"] == 2, "the padj-failing site must be excluded"

    frame.loc[2, "padj"] = 0.03
    out = call_dmrs(frame, p_column="pvalue", select_column="padj",
                    site_p_cutoff=0.05, min_sites=3)
    assert out.iloc[0]["n_sites"] == 3
    expected = stats.chi2.sf(-2.0 * np.log([0.01, 0.02, 0.03]).sum(), 6)
    assert out.iloc[0]["region_p"] == pytest.approx(expected)
    # Feeding padj into Fisher instead would give a larger, double-corrected
    # region p -- the mistake this test exists to prevent, so pin it is not the
    # answer.
    double_corrected = stats.chi2.sf(-2.0 * np.log([0.03, 0.03, 0.03]).sum(), 6)
    assert out.iloc[0]["region_p"] < double_corrected / 3.0


# --- the calibration claim is part of the contract ------------------------
def test_summary_reports_the_pooled_rho_and_how_the_null_was_corrected():
    """The correlation the p-values were corrected with is not optional context.

    It is the one number that cannot be recovered from the table, so it has to be
    in the summary; leaving it out makes the p-values uninterpretable.
    """
    frame = _sites(
        [("chr1", 100 + 10 * i, 110 + 10 * i, 0.001, 0.4) for i in range(4)]
    )
    summary = dmr_summary(call_dmrs(frame, max_gap=500, min_sites=3))
    assert "pooled_rho" in summary
    assert 0.0 <= summary["pooled_rho"] < 1.0
    assert "Satterthwaite" in summary["null_correction"]
    assert "exactly Fisher" in summary["null_correction"]


def test_summary_carries_the_before_and_after_measurement():
    """A correction claim is only checkable against the uncorrected number."""
    frame = _sites(
        [("chr1", 100 + 10 * i, 110 + 10 * i, 0.001, 0.4) for i in range(4)]
    )
    calibration = dmr_summary(call_dmrs(frame, max_gap=500, min_sites=3))["calibration"]

    before = calibration["measured_fraction_region_p_below_0.05_uncorrected"]
    after = calibration["measured_fraction_region_p_below_0.05_corrected"]
    # The control must be the control: at rho = 0 both agree with the nominal rate.
    assert before["k_6_rho_0.0"] == pytest.approx(0.05, abs=0.01)
    assert after["k_6_rho_0.0"] == pytest.approx(0.05, abs=0.01)
    # Uncorrected must grow with correlation; corrected must not.
    ordered = [before[k] for k in ("k_6_rho_0.0", "k_6_rho_0.3",
                                   "k_6_rho_0.6", "k_6_rho_0.9")]
    assert ordered == sorted(ordered), ordered
    assert ordered[-1] > 3.0 * ordered[0], ordered
    for key, value in after.items():
        assert value == pytest.approx(0.05, abs=0.015), (key, value)


def test_at_rho_zero_the_correction_is_exactly_fishers_test():
    """The property every correction must have, and the gate the two failures broke.

    With `pool_rho=0` the scaled chi-square must collapse to `chi2(2k)` exactly.
    A correction that does not reproduce Fisher under independence is adjusting
    for something that is not there, and this is how that was caught twice.
    """
    frame = pd.DataFrame({
        "chrom": ["chr1"] * 3, "start": [100, 150, 200], "end": [110, 160, 210],
        "delta_beta": [0.3, 0.3, 0.3], "pvalue": [0.01, 0.02, 0.03],
    })
    out = call_dmrs(frame, p_column="pvalue", min_sites=3, pool_rho=0.0)
    assert out.iloc[0]["region_p"] == pytest.approx(
        stats.chi2.sf(-2.0 * np.log([0.01, 0.02, 0.03]).sum(), 2 * 3)
    )


def test_the_correction_makes_a_correlated_region_less_significant():
    """Direction of the effect: more correlation, larger p. Not the other way."""
    frame = pd.DataFrame({
        "chrom": ["chr1"] * 3, "start": [100, 150, 200], "end": [110, 160, 210],
        "delta_beta": [0.3, 0.3, 0.3], "pvalue": [0.01, 0.02, 0.03],
    })
    p_uncorrected = call_dmrs(frame, p_column="pvalue", min_sites=3,
                              pool_rho=0.0).iloc[0]["region_p"]
    p_corrected = call_dmrs(frame, p_column="pvalue", min_sites=3,
                            pool_rho=0.8).iloc[0]["region_p"]
    assert p_corrected > p_uncorrected


def _background_frame(rng, *, n_regions=60, n_bg=2000, shift=0.0, rho=0.0):
    """A frame with `n_regions` candidate runs and `n_bg` non-candidate sites.

    rho is estimated from the background, so the test needs both kinds of site in
    the same frame: candidates to form regions, background to measure with.
    """
    rows = []

    # Background: p > 0.05 so they never merge into a region. Constant positive
    # direction, because a varying delta_beta would split a run by sign and the
    # "no region from background" property would then be incidental rather than
    # guaranteed by the p-value cut.
    for i in range(n_bg):
        z = rng.standard_normal() + shift
        rows.append({
            "chrom": "chr3", "start": i * 2, "end": i * 2 + 1,
            # The delta's sign carries the direction, and `_site_statistics`
            # reconstructs the signed z from it. Writing a constant positive
            # delta would turn every background statistic positive and the
            # adjacent products would then all be positive.
            "delta_beta": 0.01 * np.sign(z),
            "pvalue": float(min(2.0 * stats.norm.sf(abs(z)), 1.0)),
        })

    # Candidates: far away on chr2 so no pair of them is a neighbour of the
    # background, and each run of six is separated by a gap above max_gap.
    for r in range(n_regions):
        base = 10_000_000 + r * 10_000
        for i in range(6):
            rows.append({
                "chrom": "chr2", "start": base + 10 * i, "end": base + 10 * i + 1,
                "delta_beta": 0.3,
                "pvalue": 1e-4,
            })
    return pd.DataFrame(rows)


def test_pooled_rho_is_measured_on_the_background_not_on_the_candidates():
    """Using the candidate sites would read the effect as correlation.

    Candidates are selected for significance and merged by direction, so their
    statistics share a sign by construction; the uncentred product then reports
    near-perfect correlation whatever the truth. Measured on a true rho of 0.6,
    candidates returned 0.960 while the background returned 0.599.
    """
    rng = np.random.default_rng(0)
    frame = _background_frame(rng)
    out = call_dmrs(frame, p_column="pvalue", min_sites=6)
    # 60 planted regions, plus occasionally a chance run of six background sites
    # under the p-value cut -- which is the test working, not failing.
    assert len(out) >= 60, len(out)
    # Background is i.i.d. with no correlation to find, so the estimate must be
    # near zero. This is the mirror of the candidate-based estimate saturating.
    assert abs(out.attrs["pool_rho"]) < 0.3, out.attrs["pool_rho"]


def test_pooled_rho_reads_a_concordant_background_as_correlated():
    """The upper end: a background whose neighbours agree must register."""
    rng = np.random.default_rng(1)
    rows = []
    for i in range(0, 2000, 6):
        # One background value per run of six: perfectly concordant neighbours.
        z = rng.standard_normal()
        for j in range(6):
            rows.append({
                "chrom": "chr1", "start": (i + j) * 2, "end": (i + j) * 2 + 1,
                "delta_beta": 0.01,
                "pvalue": float(min(2.0 * stats.norm.sf(abs(z)), 1.0)),
            })
    for r in range(60):
        base = 10_000_000 + r * 10_000
        for j in range(6):
            rows.append({
                "chrom": "chr2", "start": base + 10 * j, "end": base + 10 * j + 1,
                "delta_beta": 0.3,
                "pvalue": 1e-4,
            })
    out = call_dmrs(pd.DataFrame(rows), p_column="pvalue", min_sites=6)
    assert out.attrs["pool_rho"] > 0.9, out.attrs["pool_rho"]


def test_satterthwaite_scale_collapses_to_fisher_at_zero():
    from easyepi.methylation_regions import satterthwaite_scale

    a, nu = satterthwaite_scale(0.0, 6)
    assert (a, nu) == (1.0, 12.0)
    # And the divisor grows with the square of rho, not linearly.
    a1, _ = satterthwaite_scale(0.5, 6)
    a2, _ = satterthwaite_scale(1.0, 6)
    assert a1 == pytest.approx(1.0 + 5 * 0.25)
    assert a2 == pytest.approx(6.0)
