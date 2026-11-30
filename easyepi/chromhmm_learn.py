"""ChromHMM-compatible state learning, in one call.

This sits on top of two modules that are each verified against the JAR:

    chromhmm_binarize.binarize_peaks   on-disk BED -> binary matrix
    chromhmm_port.train_parameters     binary matrix -> HMM parameters

What `learn_states_chromhmm` adds is the glue: reading a cellmark table, building
one matrix per (cell, chromosome), calling the EM, and writing a model file whose
layout matches `model_<states>_<seed>.txt` so the two can be diffed directly.

Why a separate entry point instead of replacing `histone_states.learn_states`:
that function fits `hmmlearn.CategoricalHMM` to base-2-encoded observations. It is
a valid model but not ChromHMM, and its parameters cannot be compared with the
JAR's. Both stay: this one is ChromHMM-compatible, the other is the original
dense encoding. `backend=` in the CLI selects between them, and the result dict
always says which one ran.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, List, Sequence

import numpy as np

from .chromhmm_binarize import binarize_peaks
from .chromhmm_port import train_parameters
from .java_random import chromhmm_random_init


def read_cellmark_table(path: str | Path) -> List[tuple[str, str, str]]:
    """Read `cell<TAB>mark<TAB>bedfile`, skipping blank and comment lines."""
    rows = []
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        f = line.split("\t")
        if len(f) != 3:
            raise ValueError(
                f"{path}: expected 3 tab-separated columns, got {len(f)}: {line!r}")
        rows.append((f[0].strip(), f[1].strip(), f[2].strip()))
    return rows


def build_matrix(cellmark: Sequence[tuple[str, str, str]], cell: str, chrom: str,
                 chrom_length: int, resolution: int, base_dir: str | Path,
                 anchor: str = "start") -> tuple[np.ndarray, List[str]]:
    """One (bins, marks) int8 matrix for a cell, marks in sorted order.

    Marks are sorted so the column order is deterministic and matches the JAR,
    which also sorts the mark set before writing the binary file.
    """
    base = Path(base_dir)
    entries = [(m, f) for (c, m, f) in cellmark if c == cell]
    if not entries:
        raise ValueError(f"cell {cell!r} not present in the cellmark table")
    marks = sorted({m for m, _ in entries})
    n_bins = chrom_length // resolution

    cols = []
    for mark in marks:
        files = [base / f for (m, f) in entries if m == mark]
        cols.append(binarize_peaks(files, chrom, n_bins, resolution, anchor=anchor))
    return np.stack(cols, axis=1), marks


def learn_states_chromhmm(marks: np.ndarray, n_states: int, *, seed: int = 0,
                          max_iter: int = 200,
                          convergediff: float = 0.001,
                          zero_transition_power: int = 8,
                          sparse_transitions: bool = True) -> Dict[str, Any]:
    """Run ChromHMM's EM on a binary matrix.

    Mirrors `LearnModel -init random -s <seed> -r <max_iter> -d <convergediff>`:
    draw parameters from `java.util.Random(seed)`, then iterate Baum-Welch until
    the absolute log-likelihood change is below `convergediff` (only when
    `convergediff >= 0`) or `max_iter` is reached.

    Note on flags: ChromHMM's `-d` is the convergence delta and `-p` is the number
    of processes. Reading `-p` as precision, which is easy to do, produces
    command lines the JAR rejects.
    """
    marks = np.asarray(marks, dtype=np.int8)
    if marks.ndim != 2:
        raise ValueError("marks must be a (bins, marks) matrix")
    n_marks = marks.shape[1]

    # Java's RNG, not numpy's: `LearnModel -init random -s <seed>` draws from
    # java.util.Random(seed), and a different stream reaches a different local
    # optimum. See java_random.py for the verification against the JDK.
    pi, tr, em = chromhmm_random_init(n_states, n_marks, seed)
    probinit = np.asarray(pi, dtype=float)
    transitions = np.asarray(tr, dtype=float)
    emissions = np.asarray(em, dtype=float)

    out = train_parameters(
        [marks], probinit, transitions, emissions,
        max_iter=max_iter,
        convergediff=convergediff,
        zero_transition_power=zero_transition_power,
        sparse_transitions=sparse_transitions,
    )
    out["n_states"] = n_states
    out["n_marks"] = n_marks
    out["init"] = "E"          # 'E' = random, matching the JAR's model header
    out["seed"] = seed
    out["backend"] = "chromhmm-port"
    return out


def write_model(path: str | Path, model: Dict[str, Any]) -> Path:
    """Write a model file byte-compatible with the JAR's `model_<S>_<seed>.txt`.

    Header: `<states>\\t<marks>\\t<init>\\t<loglik>\\t<iterations>`.
    Then one `probinit`, `states*states` `transitionprobs`, and
    `states*marks*2` `emissionprobs` rows, 1-indexed like the Java.
    """
    p = Path(path)
    S, M = model["n_states"], model["n_marks"]
    lines = [f"{S}\t{M}\t{model['init']}\t{model['loglik']!r}\t{model['iterations']}"]

    for i in range(S):
        lines.append(f"probinit\t{i + 1}\t{model['probinit'][i]!r}")
    for i in range(S):
        for j in range(S):
            lines.append(f"transitionprobs\t{i + 1}\t{j + 1}\t{model['transitions'][i, j]!r}")
    names = model.get("mark_names") or [f"M{k + 1}" for k in range(M)]
    for i in range(S):
        for k in range(M):
            p1 = float(model["emissions"][i, k])
            lines.append(
                f"emissionprobs\t{i + 1}\t{k}\t{names[k]}\t{1 - p1!r}\t{p1!r}")

    p.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return p


def learn_from_bed(cellmark_path: str | Path, out_dir: str | Path, *, cell: str,
                   chrom: str, chrom_length: int, n_states: int,
                   resolution: int = 200, seed: int = 0,
                   anchor: str = "start", bed_dir: str | Path | None = None,
                   **kwargs) -> Dict[str, Any]:
    """Convenience wrapper: cellmark table + BED dir -> model + summary.

    `bed_dir` is where the BED files named in the table live. It defaults to the
    table's own directory, which is right when the table sits next to the BEDs and
    wrong when it does not -- ChromHMM's own BinarizeBed takes the mark directory
    as a separate argument for the same reason.
    """
    base = Path(bed_dir) if bed_dir is not None else Path(cellmark_path).parent
    table = read_cellmark_table(cellmark_path)
    matrix, marks = build_matrix(table, cell, chrom, chrom_length, resolution,
                                 base, anchor=anchor)

    model = learn_states_chromhmm(matrix, n_states, seed=seed, **kwargs)
    model["mark_names"] = marks
    model["cell"] = cell
    model["chrom"] = chrom
    model["resolution"] = resolution
    model["n_bins"] = int(matrix.shape[0])
    model["anchor"] = anchor

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    model_path = write_model(out / f"model_{n_states}_{seed}.txt", model)
    model["model_file"] = str(model_path)
    model.pop("history", None)
    (out / "summary.json").write_text(
        json.dumps({k: v for k, v in model.items()
                    if k not in ("probinit", "transitions", "emissions")},
                   indent=2, default=str),
        encoding="utf-8")
    return model
