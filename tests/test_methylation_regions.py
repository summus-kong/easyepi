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


def test_summary_states_the_independence_limitation():
    frame = _sites(
        [("chr1", 100 + 10 * i, 110 + 10 * i, 0.001, 0.4) for i in range(4)]
    )
    summary = dmr_summary(call_dmrs(frame, max_gap=500, min_sites=3))
    assert summary["called"] >= 0
    assert "anti-conservative" in summary["limits"]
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
def test_summary_states_the_measured_anti_conservatism_not_just_the_direction():
    """`anti-conservative` was qualitative; the result now carries the number.

    Two corrections were built, measured against a null control, and thrown
    away (reduced degrees of freedom: 0.137 at rho=0 where it must give 0.05;
    variance rescaling: impossible, the statistic's mean is 2k at every rho).
    What remains is an honest statement of size, and it must be in the result
    so a reader does not have to find this module's docstring to learn it.
    """
    frame = _sites([("chr1", 100 + 10 * i, 110 + 10 * i, 0.001, 0.4) for i in range(4)])
    summary = dmr_summary(call_dmrs(frame, max_gap=500, min_sites=3))

    calibration = summary["calibration"]
    assert calibration["nominal_region_alpha"] == 0.05
    measured = calibration["measured_fraction_region_p_below_0.05"]
    # The control must be the control: independence reproduces the nominal rate.
    assert measured["rho_0.0"] == pytest.approx(0.05, abs=0.01)
    # And the cost must be monotone in correlation, or "it grows" is not a claim.
    ordered = [measured[k] for k in ("rho_0.0", "rho_0.3", "rho_0.6", "rho_0.9")]
    assert ordered == sorted(ordered), ordered
    assert measured["rho_0.6"] > 2.0 * measured["rho_0.0"], measured


def test_summary_says_a_region_is_a_screen_not_a_calibrated_test():
    """The wording has to survive a reader who only sees metrics.json."""
    frame = _sites([("chr1", 100 + 10 * i, 110 + 10 * i, 0.001, 0.4) for i in range(4)])
    limits = dmr_summary(call_dmrs(frame, max_gap=500, min_sites=3))["limits"]
    assert "2-3x" in limits
    assert "screen" in limits
    assert "not equivalent to DSS" in limits
    # The failed corrections must be named, not quietly forgotten.
    assert "failed their own null control" in limits


def test_region_p_is_the_plain_fisher_statistic():
    """No degrees-of-freedom correction: that was tried and rejected on measurement.

    Pinned because "improving" this line is the obvious-looking change that the
    calibration control rejects. If someone adds a df correction here, this
    fails and they have to read why the module docstring says not to.
    """
    frame = pd.DataFrame({
        "chrom": ["chr1"] * 3, "start": [100, 150, 200], "end": [110, 160, 210],
        "delta_beta": [0.3, 0.3, 0.3], "pvalue": [0.01, 0.02, 0.03],
    })
    out = call_dmrs(frame, p_column="pvalue", min_sites=3)
    # Exactly chi2 with 2*k df, no divisor and no rescaling.
    assert out.iloc[0]["region_p"] == pytest.approx(
        stats.chi2.sf(-2.0 * np.log([0.01, 0.02, 0.03]).sum(), 2 * 3)
    )
