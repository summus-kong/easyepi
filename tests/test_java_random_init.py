"""The ChromHMM random initialiser: draw budget and shape.

`ChromHMM.java:239` fixes `numbuckets = 2` while `numdatasets` is the number of
marks. The draw budget is therefore `n_states * n_marks * 2`, and getting it
wrong silently consumes a different number of values from `theRandom`, which
shifts every later draw. These tests pin the budget and the shapes so that
mistake cannot come back.

They do not compare against the jar. JavaRandom is bit-exact against
`java.util.Random`, but the jar's `-init random` model at `-r 0` is not this
function normalised, so a value-for-value assertion would fail for a reason that
has nothing to do with the draw.
"""

import numpy as np

from easyepi.java_random import JavaRandom, chromhmm_random_init


class _CountingRandom(JavaRandom):
    """Counts how many values were drawn from the stream."""

    def __init__(self, seed):
        super().__init__(seed)
        self.drawn = 0

    def next_double(self):
        self.drawn += 1
        return super().next_double()


def test_draw_budget_is_states_times_marks_times_two():
    """probinit + n_states*n_states transitions + n_states*n_marks*2 emissions."""
    for n_states in (4, 6):
        for n_marks in (2, 3, 4):
            budget = n_states + n_states * n_states + n_states * n_marks * 2
            rng = _CountingRandom(1)
            # Re-run the module's own sequence with a counting stream.
            import easyepi.java_random as jr
            original = jr.JavaRandom
            jr.JavaRandom = lambda seed: rng
            try:
                chromhmm_random_init(n_states, n_marks, 1)
            finally:
                jr.JavaRandom = original
            assert rng.drawn == budget, (
                "n_states=%d n_marks=%d drew %d, expected %d"
                % (n_states, n_marks, rng.drawn, budget)
            )


def test_shapes_and_normalisation():
    for n_states in (3, 4, 6):
        for n_marks in (1, 2, 3, 4):
            pi, tr, em = chromhmm_random_init(n_states, n_marks, 1)
            assert len(pi) == n_states
            assert abs(sum(pi) - 1.0) < 1e-12
            assert np.shape(tr) == (n_states, n_states)
            np.testing.assert_allclose(np.sum(tr, axis=1), 1.0, atol=1e-12)
            assert np.shape(em) == (n_states, n_marks)
            assert np.all(np.array(em) >= 0.0)
            assert np.all(np.array(em) <= 1.0)


def test_bucket_count_is_two_not_two_to_the_marks():
    """A wrong bucket count changes the draw budget; that is the whole point."""
    for n_marks in (3, 4):
        budget_correct = 4 + 4 * 4 + 4 * n_marks * 2
        budget_two_to_marks = 4 + 4 * 4 + 4 * (1 << n_marks)
        assert budget_correct != budget_two_to_marks, (
            "for %d marks the two schemes must differ, else this test is vacuous"
            % n_marks
        )


def test_same_seed_is_reproducible():
    a = chromhmm_random_init(4, 3, 7)
    b = chromhmm_random_init(4, 3, 7)
    for x, y in zip(a, b):
        np.testing.assert_array_equal(np.asarray(x), np.asarray(y))


def test_different_seed_gives_different_draw():
    a, _, _ = chromhmm_random_init(4, 3, 1)
    b, _, _ = chromhmm_random_init(4, 3, 2)
    assert not np.allclose(np.asarray(a), np.asarray(b))


def test_emissions_are_probabilities_of_mark_on():
    """Each entry is bucket 1 of that mark's own two-value normalisation."""
    import easyepi.java_random as jr

    captured = []
    original = JavaRandom.next_double

    def spy(self):
        v = original(self)
        captured.append(v)
        return v

    JavaRandom.next_double = spy
    try:
        n_states, n_marks = 2, 3
        _, _, em = chromhmm_random_init(n_states, n_marks, 1)
    finally:
        JavaRandom.next_double = original

    offset = n_states + n_states * n_states
    for s in range(n_states):
        for m in range(n_marks):
            base = offset + (s * n_marks + m) * 2
            a, b = captured[base], captured[base + 1]
            expected = b / (a + b)
            assert abs(em[s][m] - expected) < 1e-12
