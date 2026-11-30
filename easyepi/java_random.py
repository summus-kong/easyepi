"""`java.util.Random`, ported exactly, plus ChromHMM's parameter draw order.

Why this exists
---------------
`LearnModel -init random -s <seed>` initialises parameters with
`new Random(nseed).nextDouble()`. Reproducing its output requires the same
stream, and numpy's generators are a different stream by construction. Measured:
with my numpy-based init the port reached log-likelihood -4063.692 while the JAR
reached -4063.174 on identical binary input -- the EM is the same, the starting
point was not.

Java's generator is a 48-bit linear congruential generator (java.util.Random
javadoc, "The algorithm treats the seed as being a 48-bit value"):

    seed = (seed * 0x5DEECE66D + 0xB) & ((1 << 48) - 1)

    next(bits):  seed = (seed ^ multiplier) & mask          # on first call
                 seed = (seed * multiplier + addend) & mask
                 return seed >> (48 - bits)

    nextDouble(): (next(26) << 27) + next(27)) / (1 << 53)

Both the 26-bit low half and the 27-bit high half round *down* via the shift, and
the sum is divided by 2**53 -- that is what makes the value land in [0,1).

Verified against the JDK on this host: seed 1 gives
    0.7308781907032909, 0.41008081149220166, 0.20771484130971707, ...
and `test_java_random.py` pins that.
"""
from __future__ import annotations

from typing import List

MULTIPLIER = 0x5DEECE66D
ADDEND = 0xB
MASK = (1 << 48) - 1


class JavaRandom:
    """Bit-exact port of `java.util.Random`."""

    __slots__ = ("_seed",)

    def __init__(self, seed: int) -> None:
        # Java XORs the user seed with the multiplier: setSeed does
        # `this.seed = (seed ^ MULTIPLIER) & MASK;`
        self._seed = (seed ^ MULTIPLIER) & MASK

    def next(self, bits: int) -> int:
        if not 1 <= bits <= 32:
            raise ValueError("bits must be 1..32")
        self._seed = (self._seed * MULTIPLIER + ADDEND) & MASK
        return self._seed >> (48 - bits)

    def next_double(self) -> float:
        return ((self.next(26) << 27) + self.next(27)) / float(1 << 53)


def chromhmm_random_init(n_states: int, n_marks: int, seed: int):
    """Port of `ChromHMM.randomlyInitializeParams` (ChromHMM.java:2830).

    The draw order is load-bearing:

      1. `probinit`: n_states draws, normalised over the whole vector
      2. `transitionprobs`: n_states x n_states draws, normalised **per row**
      3. `emissionprobs`: n_states x n_datasets x n_buckets draws, normalised
         **per (state, dataset)** across the buckets

    Step 3 is easy to get wrong. `ChromHMM.java:239` fixes `numbuckets = 2`,
    while `numdatasets` is the number of marks: the table is
    `[state][dataset][bucket]` and each (state, dataset) pair is normalised over
    its own two values. With three marks that is 6 draws per state, not 8.
    Normalising over one dataset of `2**n_marks` buckets consumes a different
    number of values from `theRandom`, so every later draw shifts.

    Returns (probinit, transitions, emissions) where `emissions` is
    (n_states, n_marks) with P(mark=1) taken from bucket 1 of that mark's
    dataset.

    Not verified to agree with the jar value-for-value. `JavaRandom` below is
    bit-exact against `java.util.Random`, and this function follows the source
    line by line, but the jar's `-init random` output at `-r 0` does not equal
    this function normalised: the jar applies further handling between the draw
    and the model file. Treat the two initialisations as the same procedure, not
    as reproducible from each other.
    """
    rng = JavaRandom(seed)

    probinit = [rng.next_double() for _ in range(n_states)]
    s = sum(probinit)
    probinit = [v / s for v in probinit]

    transitions: List[List[float]] = []
    for _ in range(n_states):
        row = [rng.next_double() for _ in range(n_states)]
        s = sum(row)
        transitions.append([v / s for v in row])

    # ChromHMM.java:239  numbuckets = 2  and numdatasets = number of marks.
    # Each dataset is on/off, so the draw budget is n_states * n_marks * 2
    # and each (state, dataset) pair is normalised over its own two buckets.
    n_buckets = 2
    buckets: List[List[float]] = []
    for _state in range(n_states):
        for _dataset in range(n_marks):
            vals = [rng.next_double() for _ in range(n_buckets)]
            s = sum(vals)
            buckets.append([v / s for v in vals])

    # buckets is laid out [state][dataset][bucket] with n_buckets == 2, and
    # dataset m corresponds to mark m. P(mark on) is bucket 1 of that dataset.
    emissions = []
    for state in range(n_states):
        per_mark = []
        for m in range(n_marks):
            pair = buckets[state * n_marks + m]
            per_mark.append(pair[1])
        emissions.append(per_mark)

    return probinit, transitions, emissions
