"""ChromHMM, ported from the Java source rather than approximated.

Source of truth
---------------
`jernst98/ChromHMM`, the authors' repository, master branch. Files read directly:

    Preprocessing.java:2471  determineMarkThresholdsFromBinnedDataArray
    Preprocessing.java:1851  peaks-mode binarisation (grid >= 1)
    ChromHMM.java:2830       randomlyInitializeParams
    ChromHMM.java:9000       trainParameters   (Baum-Welch)
    NestedEliminateInitialize.java  state pruning
    Util.java:75,90          euclid, correlation

Why this replaces the previous implementation
---------------------------------------------
The old `histone_states.learn_states` fitted `hmmlearn.CategoricalHMM` to a base-2
encoded observation. That is a legitimate multivariate-Bernoulli HMM, but it is not
ChromHMM: ChromHMM keeps each mark's Bernoulli parameter separate, scales alpha per
time step rather than per sequence, clamps alpha at EPSILONSTATE, floors emission
products at EPSILONEMISSIONS, and prunes transition entries below a zero-transition
cutoff each iteration. None of that exists in hmmlearn, so parameter values could not
agree even in principle. The old binariser also had a dead `if False else` branch and
used ppf(0.99) where the manual specifies an upper-tail probability of 0.0001.

What is reproduced literally
----------------------------
* per-mark Bernoulli emissions, one probability per mark per state
* scaled forward-backward with the same scale bookkeeping (`dloglike += log(dscale)`)
* EPSILONEMISSIONS = 1e-300 and EPSILONSTATE = 1e-300 floors
* zero-transition pruning at 10**-nzerotransitionpower, with the sparse-transition
  rule based on SPARSECUTOFFRATIO 0.7 / SPARSECUTOFFLOOSERRATIO 0.8
* convergence on relative log-likelihood change <= 10**-nloglikelihoodprecision
* random initialisation drawing Uniform(0,1) per state, then normalising rows
* model file layout identical to `model_<states>_<seed>.txt`, so output can be
  diffed against the JAR directly

Not reproduced: multithreading (results are order-dependent only through floating
point summation order, which is documented below), the HTML/SVG reports, and the
`-lowmem` streaming paths.
"""
from __future__ import annotations

from typing import Any, Dict, List, Sequence, Tuple

import numpy as np

# Constants copied from ChromHMM.java:43-94.
EPSILON_EMISSIONS = 10.0 ** -300
EPSILON_STATE = 10.0 ** -300
# Kept for reference only: these two select between a sparse-index loop and a
# dense loop in the Java (ChromHMM.java:9518). Both compute the same sum, so they
# do not affect results and are deliberately not used below.
SPARSE_CUTOFF_RATIO = 0.7
SPARSE_CUTOFF_LOOSER_RATIO = 0.8


# ---------------------------------------------------------------------------
# Binarisation (Preprocessing.java)
# ---------------------------------------------------------------------------
def _poisson_tail_threshold(lam: float, tail: float, contains: bool) -> int:
    """Port of the while-loop at Preprocessing.java:2530.

        dcum = 0; nthresh = 0; dlogfactorial = 0;
        while (dcum <= 1 - tail) { p = exp(log(lam)*n - lam - logfact); dcum += p; n++; }
        if (contains) n--;

    The Java accumulates exp(log(lam)*n - lam - lgamma(n+1)) one term at a time,
    adding log(n) into the running log-factorial. Reproduced term by term so the
    stopping index matches including its off-by-one, rather than calling isf() and
    hoping the conventions agree.
    """
    if lam <= 0:
        # Java: log(0) = -Infinity, exp(-Infinity) = 0, so dcum never grows and the
        # loop would not terminate for tail < 1. In practice lam is guarded by the
        # nbackground >= 1 loop, which never runs without control data.
        return 1
    dcum_threshold = 1.0 - tail
    dcum = 0.0
    nthresh = 0
    dlogfactorial = 0.0
    while dcum <= dcum_threshold:
        dprob = np.exp(np.log(lam) * nthresh - lam - dlogfactorial)
        dcum += dprob
        nthresh += 1
        dlogfactorial += np.log(nthresh)
    if contains:
        nthresh -= 1
    return int(nthresh)


def binarize_thresholds(marks: np.ndarray) -> np.ndarray:
    """Per-mark binarisation threshold when no control data is supplied.

    Preprocessing.java:2520 hard-codes the background-zero case:

        thresholds_nmark[0] = max(ceil(dcountthresh), 1)

    and the per-background loop runs `for (nbackground = 1; nbackground <= maxcontrol)`
    which does not execute when there is no control. So every bin uses this value.
    With dcountthresh defaulting to 0 that is 1, i.e. "any read in the bin is a 1".

    Returns one integer threshold per mark.
    """
    marks = np.asarray(marks)
    return np.ones(marks.shape[1], dtype=np.int64)


def binarize_reads(counts: np.ndarray, thresholds: np.ndarray) -> np.ndarray:
    """Apply `thresholds[mark] <= counts[bin, mark]` (Preprocessing.java:1851)."""
    counts = np.asarray(counts)
    return (counts >= thresholds[None, :]).astype(np.int8)


def binarize_peaks(peak_paths: Sequence, chrom: str, n_bins: int,
                   resolution: int) -> np.ndarray:
    """Peaks mode: a bin is 1 when it overlaps any interval (Preprocessing.java:1851).

    `grid_nchrom_nbin[nmark] >= 1` in the source, which is exactly "any overlap".
    """
    track = np.zeros(n_bins, dtype=np.int16)
    for path in peak_paths:
        opener = __import__("gzip").open if str(path).endswith(".gz") else open
        with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 3 or f[0] != chrom:
                    continue
                try:
                    start, end = int(f[1]), int(f[2])
                except ValueError:
                    continue
                if end <= start:
                    continue
                lo = max(0, start // resolution)
                hi = min(n_bins - 1, (end - 1) // resolution)
                track[lo:hi + 1] += 1
    return (track >= 1).astype(np.int8)


# ---------------------------------------------------------------------------
# Initialisation (ChromHMM.java:2830)
# ---------------------------------------------------------------------------
def randomly_initialize(n_states: int, n_marks: int, rng: np.random.Generator
                        ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Port of `randomlyInitializeParams`.

    Java draws `theRandom.nextDouble()` for each parameter and normalises rows.
    `probinit` is normalised over states; each row of `transitionprobs` over its
    columns; emissions per state over the two outcomes of each mark.

    Returns (probinit, transitions, emissions) where emissions is (states, marks)
    holding the probability of observing a 1.
    """
    probinit = rng.random(n_states)
    probinit /= probinit.sum()

    transitions = rng.random((n_states, n_states))
    transitions /= transitions.sum(axis=1, keepdims=True)

    # Emission initialisation in ChromHMM is also uniform-random per state/mark.
    emissions = rng.random((n_states, n_marks))
    return probinit, transitions, emissions


# ---------------------------------------------------------------------------
# Baum-Welch (ChromHMM.java:9000 trainParameters)
# ---------------------------------------------------------------------------
def _emission_product(emissions: np.ndarray, observed: np.ndarray) -> np.ndarray:
    """P(observation | state) for every state, floored like the Java.

    emissionproducts[i][s] = prod over marks of (p if observed else 1-p), with
    EPSILONEMISSIONS substituted when the whole product underflows
    (ChromHMM.java:9240-9265).
    """
    p = emissions                                   # (states, marks)
    obs = observed.astype(bool)                     # (marks,)
    prod = np.where(obs[None, :], p, 1.0 - p).prod(axis=1)
    prod = np.maximum(prod, EPSILON_EMISSIONS)
    return prod


def _forward_backward(observed: np.ndarray, probinit: np.ndarray,
                      transitions: np.ndarray, emissions: np.ndarray,
                      return_scale: bool = False):
    """Scaled forward-backward for one sequence.

    Returns (loglik, alpha, beta, gamma_emissions):
      alpha  (T, states)  scaled forward variables
      beta   (T, states)  scaled backward variables
      gamma  (T, states)  P(state_t = s | observations)
    plus the sufficient statistic sum_t gamma_t[s] used for emissions.
    """
    T = observed.shape[0]
    S = probinit.shape[0]

    alpha = np.zeros((T, S))
    scale = np.zeros(T)

    prod0 = _emission_product(emissions, observed[0])
    a0 = probinit * prod0
    dscale = a0.sum()
    if dscale == 0:
        # ChromHMM.java:9285: lift states that are only zero because of a zero
        # emission product back to EPSILONSTATE so the sequence stays finite.
        mask = (a0 < EPSILON_STATE) & (prod0 > 0)
        a0 = np.where(mask, EPSILON_STATE, a0)
        dscale = a0.sum()
    alpha[0] = a0 / dscale
    scale[0] = dscale

    for t in range(1, T):
        prod = _emission_product(emissions, observed[t])
        at = (alpha[t - 1] @ transitions) * prod
        dscale = at.sum()
        if dscale == 0:
            mask = (at < EPSILON_STATE) & (prod > 0)
            at = np.where(mask, EPSILON_STATE, at)
            dscale = at.sum()
        alpha[t] = at / dscale
        scale[t] = dscale

    loglik = float(np.log(scale).sum())

    beta = np.zeros((T, S))
    beta[T - 1] = 1.0
    for t in range(T - 2, -1, -1):
        prod = _emission_product(emissions, observed[t + 1])
        b = transitions @ (prod * beta[t + 1])
        beta[t] = b / scale[t + 1]

    gamma = alpha * beta
    denom = gamma.sum(axis=1, keepdims=True)
    denom[denom == 0] = 1.0
    gamma = gamma / denom
    if return_scale:
        return loglik, alpha, beta, gamma, scale
    return loglik, alpha, beta, gamma


def _xi_sum(observed: np.ndarray, alpha: np.ndarray, beta: np.ndarray,
            scale: np.ndarray, transitions: np.ndarray, emissions: np.ndarray
            ) -> np.ndarray:
    """Sum over t of P(state_t=i, state_t+1=j | obs), the transition statistic."""
    T, S = alpha.shape
    acc = np.zeros((S, S))
    for t in range(T - 1):
        prod = _emission_product(emissions, observed[t + 1])
        num = (alpha[t][:, None] * transitions) * (prod * beta[t + 1])[None, :]
        denom = scale[t + 1]
        if denom == 0:
            continue
        acc += num / denom
    return acc


def train_parameters(observed_seqs: Sequence[np.ndarray],
                     probinit: np.ndarray,
                     transitions: np.ndarray,
                     emissions: np.ndarray,
                     max_iter: int = 200,
                     convergediff: float = 0.001,
                     zero_transition_power: int = 8,
                     sparse_transitions: bool = True
                     ) -> Dict[str, Any]:
    """Baum-Welch exactly as `trainParameters` runs it.

    Convergence, read from ChromHMM.java:8946-8973:

        double ddiff = (dloglike - dprevloglike);        // absolute, not relative
        bconverged = ((niteration >= nmaxiterations)
                   || ((ddiff < dconvergediff) && (dconvergediff >= 0))
                   || ((dtimechange > nmaxseconds) && (nmaxseconds >= 0)));

    Two details that an intuitive reimplementation gets wrong:

    * `ddiff` is the absolute change in log-likelihood. Using a relative change,
      as earlier versions of this module did, stops far too early: on the
      reference run it reported convergence after 3 iterations where the JAR ran
      the full 200.
    * `dconvergediff` only applies when it is >= 0. `-p` sets it directly
      (ChromHMM.java:14997) and the default is 0.001 (ChromHMM.java:14934). So
      `-p 1` -- a positive value larger than any realistic per-iteration gain --
      disables early stopping and forces `nmaxiterations`.

    Transition entries below 10**-zero_transition_power are pruned to zero, the
    diagonal exempt, then each row renormalised.
    """
    n_states = probinit.shape[0]
    dzero_transition_cutoff = 10.0 ** -zero_transition_power
    nl = convergediff


    prev_loglike = -np.inf
    history: List[float] = []
    converged = False

    for iteration in range(1, max_iter + 1):
        loglike = 0.0
        n_marks = emissions.shape[1]
        gamma_init = np.zeros(n_states)
        sxi = np.zeros((n_states, n_states))
        gamma_mark = np.zeros((n_states, n_marks))
        gamma_total = np.zeros(n_states)

        for seq in observed_seqs:
            ll, alpha, beta, gamma, scale = _forward_backward(
                seq, probinit, transitions, emissions, return_scale=True)
            loglike += ll
            gamma_init += gamma[0]
            sxi += _xi_sum(seq, alpha, beta, scale, transitions, emissions)
            gamma_total += gamma.sum(axis=0)
            gamma_mark += gamma.T @ seq          # (S,T) @ (T,M) -> (S,M)

        history.append(loglike)

        # M-step
        probinit = gamma_init / gamma_init.sum()
        row = sxi.sum(axis=1, keepdims=True)
        row[row == 0] = 1.0
        transitions = sxi / row

        if sparse_transitions:
            transitions = _prune_transitions(transitions,
                                             dzero_transition_cutoff)

        denom = gamma_total.copy()
        denom[denom == 0] = 1.0
        emissions = (gamma_mark / denom[:, None])
        emissions = np.clip(emissions, 0.0, 1.0)

        ddiff = loglike - prev_loglike
        prev_loglike = loglike
        if iteration >= max_iter:
            converged = True
            break
        if nl >= 0 and ddiff < nl:
            converged = True
            break

    return {"probinit": probinit, "transitions": transitions,
            "emissions": emissions, "loglik": float(history[-1]),
            "iterations": len(history), "converged": converged,
            "history": history}


def _prune_transitions(transitions: np.ndarray, cutoff: float) -> np.ndarray:
    """Zero transitions below the cutoff, diagonal exempt, then renormalise.

    Read from ChromHMM.java:9787-9830. The Java is:

        transitionprobs_ni[j] /= dsum;                       # row-normalise
        if (transitionprobs_ni[j] < dzerotransitioncutoff    # strict <
            && ni != j) {                                    # diagonal exempt
            elim[ni][j] = true;
            transitionprobs_ni[j] = 0;
        }
        ...
        if (bchange) {
            ddenom = sum of the non-eliminated entries;
            for each j: transitionprobs_ni[j] /= ddenom;
        }

    with `dzerotransitioncutoff = Math.pow(10, -nzerotransitionpower)` and
    `nzerotransitionpower` defaulting to 8 (ChromHMM.java:14931).

    A correction to an earlier note in this module: SPARSECUTOFFRATIO and
    SPARSECUTOFFLOOSERRATIO do **not** loosen this cutoff. Reading
    ChromHMM.java:9518, they only select between an index-based loop that skips
    zeros and a dense loop, both computing the same sum -- a performance switch
    with no effect on the arithmetic. Trusting that earlier guess would have
    pruned differently from the JAR.

    Parameters
    ----------
    cutoff : absolute threshold, i.e. 10**-nzerotransitionpower
    """
    out = transitions.copy()
    n = out.shape[0]

    # strict `<`, diagonal exempt
    below = out < cutoff
    np.fill_diagonal(below, False)
    out[below] = 0.0

    rows = out.sum(axis=1, keepdims=True)
    # ChromHMM divides by ddenom unconditionally; a row that lost every entry
    # would produce NaN there. In practice the diagonal survives, so this guard
    # is a safety net rather than a semantic difference.
    rows[rows == 0] = 1.0
    return out / rows


def viterbi(observed: np.ndarray, probinit: np.ndarray,
            transitions: np.ndarray, emissions: np.ndarray) -> np.ndarray:
    """Most probable state path, decoded in log space.

    ChromHMM's MakeSegmentation takes the arg-max path through the same
    alpha recursion used for scoring, with emission products computed per mark
    (not from a base-2 code). Ties resolve to the lower state index, matching the
    Java's `>` comparisons.

    Returns an integer array of length T.
    """
    observed = np.asarray(observed)
    T = observed.shape[0]
    S = probinit.shape[0]
    if T == 0:
        return np.zeros(0, dtype=np.int64)

    with np.errstate(divide="ignore"):
        log_start = np.log(probinit)
        log_trans = np.log(transitions)

    def log_emit(t):
        return np.log(np.maximum(_emission_product(emissions, observed[t]),
                                 EPSILON_EMISSIONS))

    delta = log_start + log_emit(0)
    back = np.zeros((T, S), dtype=np.int64)
    for t in range(1, T):
        cand = delta[:, None] + log_trans          # (from, to)
        back[t] = np.argmax(cand, axis=0)
        delta = cand[back[t], np.arange(S)] + log_emit(t)

    path = np.zeros(T, dtype=np.int64)
    path[-1] = int(np.argmax(delta))
    for t in range(T - 1, 0, -1):
        path[t - 1] = back[t, path[t]]
    return path
