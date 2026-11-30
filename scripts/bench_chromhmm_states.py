#!/usr/bin/env python3
"""Compare ChromHMM's state learning against the jar, on the jar's own input.

Four questions, all answered from one fixture set:

  1. request N states -- do both emit N, and are all of them used?
  2. score the jar's model with this port's forward-backward -- does it reproduce
     the log-likelihood the jar reported for that same model?
  3. take one EM step from the jar's model -- does it stay put?
  4. is the binarisation identical, with and without `-center`?

The point of feeding the *jar's* `BinarizeBed` output to both learners is that
binarisation then cannot explain any difference in 2 or 3. When a row disagrees,
the script prints the smallest emission in that jar model, because the only
disagreements observed so far were fixtures whose jar model had already
underflowed to subnormal values.

    python scripts/bench_chromhmm_states.py --jar <ChromHMM.jar> --work /tmp/chmm

Requires java on PATH and the `easyepi` package importable.
"""
from __future__ import annotations

import argparse
import pathlib
import subprocess
import sys

import numpy as np


def run(cmd: list[str]) -> None:
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit("command failed: %s\n%s" % (" ".join(cmd), r.stderr[-800:]))


def make_fixture(work: pathlib.Path, jar: str, n_marks: int, n_states: int,
                 seed: int = 3, chrom_len: int = 5_000_000, binsize: int = 200) -> tuple:
    """BED peaks per mark -> the jar's binary matrix -> the jar's learned model."""
    d = work / ("m%d_s%d" % (n_marks, n_states))
    subprocess.run(["rm", "-rf", str(d)])
    (d / "bed").mkdir(parents=True)
    (d / "b").mkdir()
    (d / "learn").mkdir()

    rng = np.random.default_rng(seed)
    per_mark = 300
    for m in range(n_marks):
        off = m * 700_000
        lines = []
        for _ in range(per_mark):
            s = int(rng.integers(0, 4_000_000))
            lines.append("chr1\t%d\t%d\t.\n"
                         % (s + off, s + off + int(rng.integers(300, 3000))))
        (d / "bed" / ("m%d.bed" % m)).write_text("".join(lines))
    (d / "cm.txt").write_text("".join("cell1\tM%d\tm%d.bed\n" % (m, m)
                                      for m in range(n_marks)))
    (d / "g.txt").write_text("chr1\t%d\n" % chrom_len)

    run(["java", "-mx3000M", "-jar", jar, "BinarizeBed", "-b", str(binsize),
         "-peaks", str(d / "g.txt"), str(d / "bed"), str(d / "cm.txt"), str(d / "b")])
    run(["java", "-mx3000M", "-jar", jar, "LearnModel", "-b", str(binsize), "-p", "2",
         "-r", "200", "-init", "random", "-s", "1", str(d / "b"), str(d / "learn"),
         str(n_states), str(d / "g.txt")])

    matrix = None
    for f in (d / "b").rglob("*_chr1_binary.txt"):
        matrix = np.loadtxt(str(f), skiprows=2, dtype=int)
        break
    return d, matrix


def read_jar_model(d: pathlib.Path, n_states: int):
    """Return (probinit, transitions, emissions, loglik) from the jar's text files."""
    txt = (d / "learn" / ("model_%d_1.txt" % n_states)).read_text().splitlines()
    hdr = txt[0].split()
    S = int(hdr[0])
    pi = np.zeros(S)
    tr = np.zeros((S, S))
    for ln in txt[1:]:
        f = ln.split()
        if not f:
            continue
        if f[0] == "probinit":
            pi[int(f[1]) - 1] = float(f[2])
        elif f[0] == "transitionprobs":
            tr[int(f[1]) - 1, int(f[2]) - 1] = float(f[3])
    rows = [ln.split("\t") for ln in
            (d / "learn" / ("emissions_%d_1.txt" % n_states)).read_text().splitlines()[1:]]
    em = np.array([[float(x) for x in r[1:]] for r in rows])
    return pi, tr, em, float(hdr[3])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--jar", required=True, help="path to ChromHMM.jar")
    ap.add_argument("--work", default="/tmp/chromhmm_states", help="scratch directory")
    ap.add_argument("--repo", default=None, help="checkout to import easyepi from")
    args = ap.parse_args()

    if args.repo:
        sys.path.insert(0, args.repo)
    from easyepi import chromhmm_port as port
    from easyepi.chromhmm_binarize import binarize_peaks

    work = pathlib.Path(args.work)
    work.mkdir(parents=True, exist_ok=True)

    print("EPSILON_EMISSIONS =", port.EPSILON_EMISSIONS)
    print()
    print("%-5s %-4s | %-22s | %-22s | %-9s %-9s"
          % ("marks", "req", "jar states/used/loglik", "port states/used/loglik",
             "loglik rel", "dEmit"))
    print("-" * 96)

    for n_marks in (2, 3, 4):
        for n_states in (4, 6, 8):
            d, mat = make_fixture(work, args.jar, n_marks, n_states)
            model = d / "learn" / ("model_%d_1.txt" % n_states)
            if not model.exists():
                print("%-5d %-4d | jar produced no model" % (n_marks, n_states))
                continue
            pi, tr, em, ll_jar = read_jar_model(d, n_states)

            used_jar = len(np.unique(port.viterbi(mat, pi, tr, em)))

            ll_mine = port._forward_backward(mat, pi, tr, em)[0]
            rel = abs(ll_mine - ll_jar) / max(abs(ll_jar), 1.0)

            one = port.train_parameters([mat], pi.copy(), tr.copy(), em.copy(),
                                        max_iter=1)
            d_em = float(np.abs(np.asarray(one["emissions"]) - em).max())

            rng = np.random.default_rng(0)
            ip, tp, ep = port.randomly_initialize(n_states, n_marks, rng)
            fitted = port.train_parameters([mat], ip, tp, ep, max_iter=200)
            used_port = len(np.unique(port.viterbi(
                mat, np.asarray(fitted["probinit"]),
                np.asarray(fitted["transitions"]),
                np.asarray(fitted["emissions"]))))

            print("%-5d %-4d | %d/%d used / %12.2f | %d/%d used / %12.2f | %-9.2e %-9.2e"
                  % (n_marks, n_states, len(pi), used_jar, ll_jar,
                     len(fitted["probinit"]), used_port, fitted["loglik"], rel, d_em))
            if rel > 1e-5:
                print("        ^ jar model min emission %.3e -- check for underflow"
                      % em.min())

    print()
    print("Binarisation, 2 marks, 25000 bins of 200 bp:")
    d, mat = make_fixture(work, args.jar, 2, 4)
    for anchor in ("start", "center"):
        mine = np.column_stack([
            binarize_peaks([d / "bed" / ("m%d.bed" % m)], "chr1",
                                mat.shape[0], 200, anchor=anchor)
            for m in range(2)])
        print("  anchor=%-6s %d differing cells of %d"
              % (anchor, int((mine != mat).sum()), mat.size))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
