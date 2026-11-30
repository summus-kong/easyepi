"""The Poisson binariser is a default path, so its semantics are pinned here.

The bug this replaces was silent: a dead ``if False else`` branch hid a call to a
function that does not exist (``poisson.isfinite``), and the live branch used
``ppf(1 - p)`` while the docstring promised a tail probability of ``p``. The
threshold was therefore far looser than documented -- roughly 1% of bins left on
where ChromHMM's default leaves 0.01%.

These tests use the property that makes the semantic unambiguous: with a Poisson
background of mean lambda, ``values > cutoff`` must leave about ``p`` of the bins on,
because ChromHMM's ``-p`` is the tail probability, not a quantile.
"""

from __future__ import annotations

import math

import numpy as np
import pytest
from scipy.stats import poisson

from easyepi.histone_states import poisson_threshold


def _sample(lam: float, n: int = 200_000, seed: int = 0) -> np.ndarray:
    return np.random.default_rng(seed).poisson(lam, n).astype(float)


@pytest.mark.parametrize("lam", [0.5, 5.0, 50.0])
@pytest.mark.parametrize("p", [0.001, 0.01, 0.05])
def test_cutoff_keeps_the_tail_near_the_requested_probability(lam: float, p: float) -> None:
    """The on-fraction must track ``p``, not the ~1% the old code produced.

    Only an upper bound is asserted, for two reasons that come from the algorithm
    rather than from slack in the test:

    * the cutoff is an integer, so the achievable tails are discrete. For lambda=0.5
      the only options near p=0.05 are P(X>1)=0.090 and P(X>2)=0.014 -- no cutoff
      lands on 0.05, and the algorithm picks the conservative one.
    * ``contain=True`` decrements the index once, which ChromHMM documents as
      "decreasing to include the dpoissonthresh probability".

    So the honest invariant is ``achieved <= 3p``. The old behaviour used
    ``ppf(0.99)``, which yields ~1% for *every* p, and therefore fails this bound at
    p=0.001 and p=0.0001 -- which is exactly what the test is here to catch.
    """
    track, info = poisson_threshold(_sample(lam), cutoffs=(p,))
    achieved = float(track.mean())

    assert info["poissonthresh"] == pytest.approx(p)
    assert achieved <= 3.0 * p, (
        f"cutoff {info['cutoff']} leaves {achieved:.6f} of bins on, more than 3x "
        f"the requested tail {p}")
    assert achieved > 0.0


@pytest.mark.parametrize("p", [0.0001, 0.001])
def test_a_small_tail_is_much_tighter_than_the_old_quantile(p: float) -> None:
    """The regression itself: the old ``ppf(0.99)`` tail did not depend on ``p``.

    At ``p=0.001`` the old code left ~1% of bins on -- ten times too many -- because
    the cutoff came from the 99th percentile regardless of the requested tail. This
    pins the magnitude of the fix rather than only its direction.
    """
    values = _sample(5.0)
    track, _ = poisson_threshold(values, cutoffs=(p,))
    old_cutoff = int(poisson.ppf(0.99, values.mean()))
    old_tail = float((values > old_cutoff).mean())

    assert float(track.mean()) < old_tail / 3.0, (
        f"new tail {track.mean():.6f} is not meaningfully tighter than the old "
        f"{old_tail:.6f}")


def test_the_0001_default_leaves_far_less_than_a_percent_on() -> None:
    """At the default the tail is too small to estimate from a sample.

    Check it through the cutoff instead: for lambda=5, Poisson(5) has
    P(X > 15) = 6.9e-5, so 15 is the smallest cutoff below 0.0001 and 14 is not.
    """
    _, info = poisson_threshold(np.full(1000, 5.0), cutoffs=(0.0001,))
    assert info["cutoff"] == 15.0
    assert float(poisson.sf(15, 5.0)) <= 0.0001
    assert float(poisson.sf(14, 5.0)) > 0.0001


def test_default_matches_chromhmm_p_0001() -> None:
    """ChromHMM's ``-p`` defaults to 0.0001; so must ours."""
    _, info = poisson_threshold(_sample(5.0))
    assert info["poissonthresh"] == pytest.approx(0.0001)


def test_cutoff_is_never_below_one() -> None:
    """``max(..., 1, ...)`` in the source: one read in a bin is a present call.

    This is a real behaviour, not an artefact: a mark whose mean is tiny still
    cannot call a bin present at zero signal.
    """
    values = np.array([0.0, 0.0, 1.0, 0.0, 0.0] * 1000)
    _, info = poisson_threshold(values, cutoffs=(0.5,))
    assert info["cutoff"] >= 1.0


def test_count_thresh_raises_the_cutoff() -> None:
    """``ceil(countthresh)`` participates in the same max()."""
    values = _sample(5.0, 10_000)
    _, low = poisson_threshold(values, cutoffs=(0.0001,), count_thresh=0.0)
    _, high = poisson_threshold(values, cutoffs=(0.0001,), count_thresh=40.0)
    assert high["cutoff"] == pytest.approx(40.0)
    assert high["cutoff"] > low["cutoff"]


def test_larger_tail_probability_gives_a_lower_cutoff() -> None:
    values = _sample(20.0, 50_000)
    cutoffs = [poisson_threshold(values, cutoffs=(p,))[1]["cutoff"]
               for p in (0.0001, 0.001, 0.01, 0.1)]
    assert cutoffs == sorted(cutoffs, reverse=True), cutoffs


def test_all_zero_input_calls_nothing_present() -> None:
    track, info = poisson_threshold(np.zeros(1000))
    assert track.sum() == 0
    assert info["cutoff"] >= 1.0
    assert info["mean"] == 0.0


def test_all_nan_input_is_empty_not_an_error() -> None:
    track, info = poisson_threshold(np.full(100, np.nan))
    assert track.size == 100 and track.sum() == 0
    assert info["mean"] == 0.0 and info["cutoff"] == 0.0
    assert info["tail_kept"] == 0.0


def test_nan_bins_are_never_called_present() -> None:
    values = _sample(5.0, 5000)
    values[::10] = np.nan
    track, _ = poisson_threshold(values, cutoffs=(0.01,))
    assert not track[::10].any()


@pytest.mark.parametrize("p", [0.0, 1.0, -0.1, 1.5])
def test_invalid_tail_probability_is_rejected(p: float) -> None:
    with pytest.raises(ValueError, match="in \\(0, 1\\)"):
        poisson_threshold(_sample(5.0, 1000), cutoffs=(p,))


@pytest.mark.parametrize("p", [0.6, 0.9, 0.99])
def test_a_quantile_style_value_is_rejected_out_loud(p: float) -> None:
    """The old default was 0.99, which meant the opposite of what it read as.

    Rather than silently reinterpret it, the function refuses: a caller who passes
    0.99 wants something this function does not do.
    """
    with pytest.raises(ValueError, match="would keep most bins"):
        poisson_threshold(_sample(5.0, 1000), cutoffs=(p,))


def test_cutoff_matches_a_direct_cdf_accumulation() -> None:
    """Independent re-derivation, so the loop is not only tested against itself."""
    lam = 7.3
    p = 0.001
    _, info = poisson_threshold(np.full(10_000, lam), cutoffs=(p,))

    dcum, nthresh, logfact = 0.0, 0, 0.0
    while dcum <= 1.0 - p:
        dcum += math.exp(math.log(lam) * nthresh - lam - logfact)
        nthresh += 1
        logfact += math.log(nthresh)
    expected = max(nthresh - 1, 1)

    assert info["cutoff"] == float(expected)


def test_list_input_is_accepted_and_kept_aligned() -> None:
    """The CLI hands over a numpy array, but lists should not shift the indices."""
    values = [0.0, 3.0, 9.0, 0.0, 12.0] * 500
    track, _ = poisson_threshold(values, cutoffs=(0.0001,))
    assert track.shape == (len(values),)
    assert not track[::5].any()
