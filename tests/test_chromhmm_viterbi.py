"""Does the viterbi decoder agree with an exhaustive best-path search?"""
import itertools

import numpy as np
import pytest

from easyepi.chromhmm_port import viterbi


def _brute_path(obs, pi, tr, em):
    T, S = obs.shape[0], pi.shape[0]

    def e(s, t):
        p = em[s]
        o = obs[t].astype(bool)
        return float(np.where(o, p, 1 - p).prod())

    best, best_w = None, -1.0
    for path in itertools.product(range(S), repeat=T):
        w = pi[path[0]] * e(path[0], 0)
        for t in range(1, T):
            w *= tr[path[t - 1], path[t]] * e(path[t], t)
        if w > best_w:
            best, best_w = path, w
    return np.array(best)


def test_viterbi_matches_exhaustive_best_path():
    rng = np.random.default_rng(11)
    for _ in range(25):
        S, M, T = 3, 2, 5
        pi = rng.random(S); pi /= pi.sum()
        tr = rng.random((S, S)); tr /= tr.sum(axis=1, keepdims=True)
        em = rng.random((S, M)) * 0.6 + 0.2
        obs = rng.integers(0, 2, size=(T, M)).astype(np.int8)
        assert np.array_equal(viterbi(obs, pi, tr, em), _brute_path(obs, pi, tr, em))


def test_viterbi_handles_empty_input():
    pi = np.array([0.5, 0.5])
    tr = np.array([[0.5, 0.5], [0.5, 0.5]])
    em = np.array([[0.5, 0.5], [0.5, 0.5]])
    out = viterbi(np.zeros((0, 2), dtype=np.int8), pi, tr, em)
    assert out.size == 0
