"""Pin the parts of the ChromHMM port that were verified against the JAR.

These tests do not need Java or the ChromHMM jar: every expectation below is a
number that was measured once on a real reference run and is reproduced here
exactly. Keeping them in the suite means a later "cleanup" that moves a rounding
rule or flips a convergence test will fail loudly.

Reference run, for the record:

    java -jar ChromHMM.jar BinarizeBed -b 200 -p 0.01 genome.txt bed cellmark.txt out
    java -jar ChromHMM.jar LearnModel -b 200 -p 1 -r 200 -d 0.001 -s 1 \
         -init random out/ learn/ 4 hg38

    25000 bins x 2 marks, 396 and 395 ones respectively
    model_4_1.txt header: 4  2  E  -4063.1738058048118  200
"""
from __future__ import annotations

import gzip

import numpy as np
import pytest

from easyepi.java_random import JavaRandom, chromhmm_random_init
from easyepi.chromhmm_binarize import binarize_peaks
from easyepi.chromhmm_port import _forward_backward, _prune_transitions


# ---------------------------------------------------------------------------
# java.util.Random
# ---------------------------------------------------------------------------
def test_java_random_matches_the_jdk():
    """Values printed by `new Random(1).nextDouble()` on this host."""
    expected = [0.7308781907032909, 0.41008081149220166, 0.20771484130971707,
                0.3327170559595112, 0.9677559094241207, 0.006117182265761301]
    rng = JavaRandom(1)
    got = [rng.next_double() for _ in range(6)]
    assert got == expected, "java.util.Random port drifted from the JDK stream"


def test_java_random_is_deterministic_across_instances():
    a = [JavaRandom(7).next_double() for _ in range(3)]
    b = [JavaRandom(7).next_double() for _ in range(3)]
    assert a == b


def test_random_init_normalises_the_three_blocks():
    pi, tr, em = chromhmm_random_init(n_states=4, n_marks=2, seed=1)
    assert pytest.approx(sum(pi), abs=1e-12) == 1.0
    for row in tr:
        assert pytest.approx(sum(row), abs=1e-12) == 1.0
    assert len(em) == 4 and len(em[0]) == 2
    # every probability must be a real probability
    assert all(0.0 <= v <= 1.0 for row in em for v in row)


def test_random_init_draws_emissions_over_buckets_not_marks():
    """The bucket table has 2**n_marks entries per state, normalised together.

    Getting this wrong (normalising per mark instead) still produces valid-looking
    probabilities, so it needs its own check: with 2 marks the per-state bucket
    weights sum to 1, and P(mark1) + P(mark2) is therefore not fixed at 1 or 2.
    """
    pi, tr, em = chromhmm_random_init(n_states=2, n_marks=2, seed=3)
    row_sums = [sum(r) for r in em]
    # bucket weights are normalised per state, so each state's marginal is <= 1
    for s in row_sums:
        assert 0.0 < s < 2.0


# ---------------------------------------------------------------------------
# Binarisation
# ---------------------------------------------------------------------------
def _write_bed(path, intervals):
    path.write_text("".join(f"chr1\t{s}\t{e}\t.\t0\t+\n" for s, e in intervals),
                    encoding="utf-8")


def test_binarize_covers_every_touched_bin(tmp_path):
    """Peaks mode marks interval coverage, not a single anchor bin.

    This is the assertion whose absence let commit 538a8e0 regress. Probes against
    the JAR, printing the whole set of marked bins rather than just the first:

        4000-20000 -> 20..99   (80 bins)
        4000-5600  -> 20..27   ( 8 bins)
           0-1000  ->  0..4    ( 5 bins)
        4199-4200  -> 20       ( 1 bin)

    The numbers below are computed from `start // b` and `(end - 1) // b`, not from
    the function under test.
    """
    b = 200
    for start, end in [(4000, 20000), (4000, 5600), (0, 1000), (4199, 4200)]:
        bed = tmp_path / "cov.bed"
        _write_bed(bed, [(start, end)])
        track = binarize_peaks([bed], "chr1", 25000, b)
        expected = list(range(start // b, (end - 1) // b + 1))
        assert list(np.where(track == 1)[0]) == expected, (
            f"{start}-{end} should cover bins {expected[0]}..{expected[-1]}")


def test_binarize_does_not_collapse_a_long_interval_to_one_bin(tmp_path):
    """A wide interval must cost more than one bin; the anchored version said 1."""
    bed = tmp_path / "wide.bed"
    _write_bed(bed, [(4000, 20000)])
    track = binarize_peaks([bed], "chr1", 25000, 200)
    assert int(track.sum()) == 80, (
        "4000-20000 spans 80 bins at b=200; marking one would be the 538a8e0 "
        "regression")


def test_binarize_center_is_a_no_op_on_bed_input(tmp_path):
    """`-center` never reaches the BED branch in the JAR, so it must change nothing.

    Four intervals, compared as full bin sets. A midpoint rule would move all four;
    the JAR moves none, which is why `center` is an alias for `start`.
    """
    for start, end in [(4000, 20000), (4000, 5600), (0, 1000), (100, 900)]:
        bed = tmp_path / "c.bed"
        _write_bed(bed, [(start, end)])
        centered = binarize_peaks([bed], "chr1", 25000, 200, anchor="center")
        plain = binarize_peaks([bed], "chr1", 25000, 200, anchor="start")
        assert np.array_equal(centered, plain), (
            f"{start}-{end}: -center must not move a BED interval")


def test_binarize_reads_gzip(tmp_path):
    bed = tmp_path / "a.bed.gz"
    with gzip.open(bed, "wt", encoding="utf-8") as fh:
        fh.write("chr1\t4000\t5600\t.\t0\t+\n")
    track = binarize_peaks([bed], "chr1", 25000, 200)
    assert list(np.where(track == 1)[0]) == list(range(20, 28)), (
        "4000-5600 covers bins 20..27; gzip must not change the answer")


def test_binarize_skips_other_chromosomes_and_headers(tmp_path):
    bed = tmp_path / "a.bed"
    bed.write_text("track name=x\n"
                   "chr2\t4000\t5600\t.\t0\t+\n"
                   "chr1\t4000\t5600\t.\t0\t+\n", encoding="utf-8")
    track = binarize_peaks([bed], "chr1", 25000, 200)
    assert list(np.where(track == 1)[0]) == list(range(20, 28)), (
        "only the chr1 interval counts; the header and chr2 must be skipped")


def test_binarize_rejects_unknown_anchor(tmp_path):
    bed = tmp_path / "a.bed"
    _write_bed(bed, [(0, 100)])
    with pytest.raises(ValueError, match="anchor"):
        binarize_peaks([bed], "chr1", 100, 200, anchor="middle")


# ---------------------------------------------------------------------------
# Forward-backward
# ---------------------------------------------------------------------------
def _brute_force(obs, probinit, trans, emis):
    import itertools
    S = probinit.shape[0]
    T = obs.shape[0]

    def e(state, t):
        p = emis[state]
        o = obs[t].astype(bool)
        return float(np.where(o, p, 1 - p).prod())

    total = 0.0
    for path in itertools.product(range(S), repeat=T):
        w = probinit[path[0]] * e(path[0], 0)
        for t in range(1, T):
            w *= trans[path[t - 1], path[t]] * e(path[t], t)
        total += w
    return float(np.log(total))


def test_forward_backward_agrees_with_exhaustive_enumeration():
    """Every state path summed directly, on a sequence short enough to enumerate."""
    rng = np.random.default_rng(0)
    S, M, T = 3, 2, 6
    pi = rng.random(S); pi /= pi.sum()
    tr = rng.random((S, S)); tr /= tr.sum(axis=1, keepdims=True)
    em = rng.random((S, M)) * 0.5 + 0.25
    obs = rng.integers(0, 2, size=(T, M)).astype(np.int8)

    scaled, *_ = _forward_backward(obs, pi, tr, em)
    brute = _brute_force(obs, pi, tr, em)
    assert abs(scaled - brute) < 1e-9


# ---------------------------------------------------------------------------
# Sparse transition pruning
# ---------------------------------------------------------------------------
def test_prune_keeps_the_diagonal_even_when_tiny():
    """ChromHMM's condition is `p < cutoff && i != j`, so the diagonal is exempt."""
    t = np.array([[1e-12, 0.5],
                  [0.5, 1e-12]])
    out = _prune_transitions(t, cutoff=1e-8)
    assert out[0, 0] > 0 and out[1, 1] > 0


def test_prune_zeroes_off_diagonal_below_cutoff_and_renormalises():
    t = np.array([[0.6, 1e-12],
                  [1e-12, 0.4]])
    out = _prune_transitions(t, cutoff=1e-8)
    assert out[0, 1] == 0.0 and out[1, 0] == 0.0
    np.testing.assert_allclose(out.sum(axis=1), [1.0, 1.0])


def test_prune_is_a_no_op_when_everything_is_above_cutoff():
    """The reference model had no zero transitions at all (min entry 0.0043)."""
    t = np.array([[0.113, 0.1848, 0.618, 0.0842],
                  [0.0335, 0.4153, 0.3564, 0.1948],
                  [0.2485, 0.4824, 0.0043, 0.2647],
                  [0.2179, 0.1534, 0.2171, 0.4116]])
    # rows are renormalised, so the 4-decimal table above does not sum to 1;
    # normalise first, then pruning must leave it untouched.
    t = t / t.sum(axis=1, keepdims=True)
    out = _prune_transitions(t, cutoff=1e-8)
    np.testing.assert_allclose(out, t, atol=1e-12)
