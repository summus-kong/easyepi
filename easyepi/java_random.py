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

    Step 3 matters and is easy to get wrong. ChromHMM stores a full
    `[state][dataset][bucket]` table where `buckets = 2**n_marks` enumerates the
    on/off combination of the marks for that dataset. With one dataset covering
    all marks, `n_datasets` is 1 and `buckets` is `2**n_marks`; the normalisation
    therefore runs across 2**n_marks values, not across the marks. Normalising
    per mark instead produces a different sampling path and a different model.

    Returns (probinit, transitions, emissions) where `emissions` is
    (n_states, n_marks) with P(mark=1), derived from the bucket table by summing
    over the buckets where that mark is on.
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

    n_buckets = 1 << n_marks
    # bucket index encodes marks 0..n_marks-1 as bits
    buckets: List[List[float]] = []
    for _state in range(n_states):
        for _dataset in range(1):                     # single dataset
            vals = [rng.next_double() for _ in range(n_buckets)]
            s = sum(vals)
            buckets.append([v / s for v in vals])

    emissions = []
    for state in range(n_states):
        row = buckets[state]
        per_mark = []
        for m in range(n_marks):
            bit = 1 << m
            per_mark.append(sum(row[b] for b in range(n_buckets) if b & bit))
        emissions.append(per_mark)

    return probinit, transitions, emissions
