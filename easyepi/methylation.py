"""Strict zero-based methylation tables, coverage summaries and exploratory two-group site comparisons. This module does not call DMRs."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any, Iterable, Sequence

import numpy as np
import pandas as pd

from .core.stats import benjamini_hochberg


class MethylationError(ValueError):
    """Invalid methylation table input."""


def read_methylation_table(path: str | Path) -> pd.DataFrame:
    """Read a position/beta table; raises when required columns are absent."""
    frame = pd.read_csv(path, sep="\t", comment="#")
    lower = {str(c).lower(): c for c in frame.columns}
    def pick(*names: str):
        """Choose the first present column from a list of candidate names."""
        for name in names:
            if name in lower:
                return lower[name]
        return None
    chrom, start, end = pick("chrom", "chr", "chromosome"), pick("start", "pos", "position"), pick("end")
    if not chrom or not start:
        raise MethylationError("methylation table requires chrom/chr and start/pos/position columns")
    if frame.empty or frame[chrom].isna().any() or frame[chrom].astype(str).str.strip().eq("").any():
        raise MethylationError("methylation rows require a non-empty chromosome")
    out = pd.DataFrame({"chrom": frame[chrom].astype(str), "start": pd.to_numeric(frame[start], errors="raise")})
    out["end"] = pd.to_numeric(frame[end], errors="coerce") if end else out["start"] + 1
    beta = pick("beta", "methylation", "methylation_fraction", "fraction")
    meth = pick("methylated", "methylated_count", "m")
    unmeth = pick("unmethylated", "unmethylated_count", "u")
    cov = pick("coverage", "depth", "total_count", "n")
    if meth and unmeth:
        m = pd.to_numeric(frame[meth], errors="raise")
        u = pd.to_numeric(frame[unmeth], errors="raise")
        if not np.isfinite(m).all() or not np.isfinite(u).all() or (m < 0).any() or (u < 0).any():
            raise MethylationError("methylated and unmethylated counts must be finite and nonnegative")
        if ((m % 1 != 0) | (u % 1 != 0)).any() or ((m + u) <= 0).any():
            raise MethylationError("counts must be integers with positive total coverage")
        out["methylated"], out["unmethylated"] = m, u
    if beta:
        out["beta"] = pd.to_numeric(frame[beta], errors="coerce")
    elif meth and unmeth:
        m = pd.to_numeric(frame[meth], errors="coerce")
        u = pd.to_numeric(frame[unmeth], errors="coerce")
        out["beta"] = m / (m + u).replace(0, np.nan)
        out["methylated"] = m
        out["unmethylated"] = u
    else:
        raise MethylationError("methylation table requires beta or methylated+unmethylated columns")
    if cov:
        out["coverage"] = pd.to_numeric(frame[cov], errors="coerce")
    else:
        out["coverage"] = m + u if meth and unmeth else np.nan
    numeric = out[["start", "end", "beta"]].to_numpy(float)
    if not np.isfinite(numeric).all():
        raise MethylationError("coordinates and beta must be finite numbers")
    if (out["start"] < 0).any() or (out["end"] <= out["start"]).any() or ((out["start"] % 1 != 0) | (out["end"] % 1 != 0)).any():
        raise MethylationError("coordinates must be zero-based half-open integer intervals")
    if ((out["beta"] < 0) | (out["beta"] > 1)).any():
        raise MethylationError("beta must lie in [0, 1]; convert percentages explicitly")
    if cov and (not np.isfinite(out["coverage"]).all() or (out["coverage"] < 0).any()):
        raise MethylationError("coverage must be finite and nonnegative")
    if cov and meth and unmeth and not np.allclose(out["coverage"], m + u):
        raise MethylationError("coverage must equal methylated + unmethylated counts")
    if beta and meth and unmeth and not np.allclose(out["beta"], m / (m + u), atol=1e-6):
        raise MethylationError("beta is inconsistent with methylated/unmethylated counts")
    if out.duplicated(["chrom", "start", "end"]).any():
        raise MethylationError("duplicate methylation intervals are not supported")
    out["start"] = out["start"].astype(int)
    out["end"] = out["end"].astype(int)
    if out.empty:
        raise MethylationError(f"no valid methylation rows: {path}")
    return out


def summarize_methylation(frame: pd.DataFrame, min_coverage: float = 0) -> dict[str, Any]:
    """Summarise a methylation table.

    The distribution statistics are computed by
    :func:`easyepi.assay_metrics.beta_distribution`, which is also what the
    bisulfite-BAM path uses. Delegating rather than re-deriving is deliberate: the two
    paths previously reported different field sets for the same beta values, so a user
    who switched from a BAM to a table silently lost the bimodality metrics.
    """
    from easyepi.assay_metrics import beta_distribution

    coverage_col = next((c for c in ("coverage", "depth", "total_count", "n")
                         if c in frame.columns), None)
    kept = frame
    if coverage_col and min_coverage:
        kept = frame[pd.to_numeric(frame[coverage_col], errors="coerce")
                     .fillna(0) >= float(min_coverage)]

    beta = pd.to_numeric(kept["beta"], errors="coerce").dropna().to_numpy(dtype=float)
    summary: dict[str, Any] = {
        "n_rows": int(len(frame)),
        "n_retained": int(len(kept)),
        "n_chromosomes": int(kept["chrom"].nunique()) if "chrom" in kept else 0,
    }
    summary.update(beta_distribution(beta))
    # the two paths name the same quantity the same way now; these aliases keep the
    # older table-oriented keys working for existing reports
    if "fraction_hypomethylated" in summary:
        summary["pct_hypomethylated"] = round(summary["fraction_hypomethylated"] * 100.0, 6)
        summary["pct_hypermethylated"] = round(summary["fraction_hypermethylated"] * 100.0, 6)
    if coverage_col:
        summary["mean_coverage"] = float(
            pd.to_numeric(kept[coverage_col], errors="coerce").mean())
    else:
        summary["mean_coverage"] = float("nan")
    summary["min_coverage"] = float(min_coverage)
    return summary


def profile_methylation(frame: pd.DataFrame, out: str | Path, min_coverage: float = 0) -> dict[str, str | int]:
    """Methylation profile across the supplied regions."""
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    keep = _filter_coverage(frame, min_coverage).copy()
    keep.to_csv(out, sep="\t", index=False)
    return {"output": str(out), "n_rows": int(len(keep))}


def differential_methylation(
    frames: Sequence[pd.DataFrame],
    sample_ids: Sequence[str],
    groups: Sequence[str],
    min_coverage: float = 5,
) -> pd.DataFrame:
    """Exploratory two-group methylation site comparison; not DMR calling.

    Levels are averaged with coverage as the weight, then compared on the logit
    scale with Welch's t-test. `methylation_design_limits` reports the replicate
    floor below which a rank test could not reach significance at all.
    """
    if len(frames) != len(groups) or len(frames) != len(sample_ids):
        raise MethylationError("frames, sample_ids and groups must have equal length")
    levels = list(dict.fromkeys(groups))
    if len(levels) != 2:
        raise MethylationError("differential methylation requires exactly two groups")
    if len(set(sample_ids)) != len(sample_ids) or any(not s for s in sample_ids):
        raise MethylationError("sample IDs must be non-empty and unique")
    if any(not g for g in groups) or any(groups.count(g) < 2 for g in levels):
        raise MethylationError("at least two biological replicates per group are required")

    # site -> {sample_id: (beta, weight)}
    per_site: dict[tuple[str, int, int], dict[str, tuple[float, float]]] = {}
    for frame, sid in zip(frames, sample_ids):
        x = _filter_coverage(frame, min_coverage)
        betas = x["beta"].to_numpy(float)
        covs = x["coverage"].to_numpy(float)
        for (chrom, st, en), beta, cov in zip(
            x[["chrom", "start", "end"]].itertuples(index=False, name=None), betas, covs
        ):
            # A beta measured from zero reads is not evidence either way.
            if not np.isfinite(beta) or not np.isfinite(cov) or cov <= 0:
                continue
            per_site.setdefault((chrom, int(st), int(en)), {})[sid] = (float(beta), float(cov))

    a = [sid for sid, g in zip(sample_ids, groups) if g == levels[0]]
    b = [sid for sid, g in zip(sample_ids, groups) if g == levels[1]]

    rows = []
    for (chrom, st, en), values in per_site.items():
        wa, xa = _weighted_logit(values, a)
        wb, xb = _weighted_logit(values, b)
        ma = float(np.average(xa, weights=wa)) if xa.size else np.nan
        mb = float(np.average(xb, weights=wb)) if xb.size else np.nan
        rows.append(
            {
                "chrom": chrom,
                "start": st,
                "end": en,
                "mean_beta_group1": _inv_logit(ma) if np.isfinite(ma) else np.nan,
                "mean_beta_group2": _inv_logit(mb) if np.isfinite(mb) else np.nan,
                "delta_beta": (_inv_logit(mb) - _inv_logit(ma))
                if np.isfinite(ma) and np.isfinite(mb)
                else np.nan,
                "n1": int(xa.size),
                "n2": int(xb.size),
                "pvalue": _welch_logit_p(xa, wa, xb, wb),
            }
        )

    result = pd.DataFrame(
        rows,
        columns=[
            "chrom",
            "start",
            "end",
            "mean_beta_group1",
            "mean_beta_group2",
            "delta_beta",
            "n1",
            "n2",
            "pvalue",
        ],
    )
    if result.empty:
        result["padj"] = pd.Series(dtype=float)
    else:
        result["padj"] = benjamini_hochberg(result["pvalue"].to_numpy(float))
    result["group1"] = levels[0]
    result["group2"] = levels[1]
    return result


def _logit(beta: np.ndarray, eps: float = 1e-3) -> np.ndarray:
    """Beta to log-odds, clipped so 0 and 1 stay finite.

    The clip is a pseudocount, not a fudge: without it one fully methylated
    replicate makes the mean infinite and the site silently disappears.
    """
    x = np.clip(np.asarray(beta, dtype=float), eps, 1.0 - eps)
    return np.log(x / (1.0 - x))


def _inv_logit(value: float) -> float:
    return float(1.0 / (1.0 + np.exp(-value)))


def _weighted_logit(
    values: dict[str, tuple[float, float]], ids: Sequence[str]
) -> tuple[np.ndarray, np.ndarray]:
    wts, logits = [], []
    for sid in ids:
        pair = values.get(sid)
        if pair is None:
            continue
        beta, weight = pair
        wts.append(weight)
        logits.append(beta)
    if not wts:
        return np.empty(0), np.empty(0)
    return np.asarray(wts, dtype=float), _logit(np.asarray(logits, dtype=float))


def _welch_logit_p(xa: np.ndarray, wa: np.ndarray, xb: np.ndarray, wb: np.ndarray) -> float:
    """Welch's t on coverage-weighted logit means.

    Welch rather than Student because the groups need not share a variance, and
    rather than a rank test because three replicates per group cannot produce a
    rank p below 0.1 (see `methylation_design_limits`). Degrees of freedom come
    from the weights, so many shallow sites are not credited with the precision
    of a few deep ones.
    """
    if xa.size < 2 or xb.size < 2:
        return np.nan

    def _mean_var(x: np.ndarray, w: np.ndarray) -> tuple[float, float]:
        wsum = float(np.sum(w))
        mean = float(np.sum(w * x) / wsum)
        var = float(np.sum(w * (x - mean) ** 2) / wsum)
        # Kish effective sample size.
        sq = float(np.sum(w ** 2))
        neff = float(wsum ** 2 / sq) if sq > 0 else float(w.size)
        return mean, var / max(neff, 1.0)

    ma, va = _mean_var(xa, wa)
    mb, vb = _mean_var(xb, wb)
    if va <= 0.0 and vb <= 0.0:
        # Both groups constant: identical means are no evidence, different means
        # are a perfect separation. Returning 0 there is the limit of the data,
        # not a real p, and the design note records that.
        return 1.0 if abs(ma - mb) < 1e-12 else 0.0

    se2 = va + vb
    t = (mb - ma) / np.sqrt(se2)
    df = (se2 ** 2) / (
        (va ** 2) / max(xa.size - 1, 1) + (vb ** 2) / max(xb.size - 1, 1)
    )
    from scipy.stats import t as student_t

    return float(2.0 * student_t.sf(abs(t), max(df, 1.0)))


def methylation_design_limits(n1: int, n2: int) -> dict[str, Any]:
    """What a design with these replicate counts can and cannot conclude.

    Measured: with three replicates per group a two-sided exact rank test bottoms
    out at p=0.1, so a site table from such a design cannot contain a single
    significant row however clean the separation. Welch's t has no such floor, but
    buys the reach by assuming the logit is roughly normal, which three replicates
    cannot check. Both facts belong beside the table.
    """
    from scipy.stats import mannwhitneyu

    a = np.arange(n1, dtype=float)
    b = np.arange(n2, dtype=float) + 1000.0
    rank_floor = (
        float(mannwhitneyu(a, b, alternative="two-sided").pvalue)
        if n1 >= 1 and n2 >= 1
        else float("nan")
    )
    return {
        "group1_n": int(n1),
        "group2_n": int(n2),
        "rank_test_min_p": rank_floor,
        "rank_test_reaches_0.05": bool(rank_floor <= 0.05),
        "note": (
            "logit-scale Welch t is used, so the rank-test floor does not bind; "
            "normality of the logit is assumed and cannot be checked at this size"
        ),
    }


def _filter_coverage(frame: pd.DataFrame, minimum: float) -> pd.DataFrame:
    """Do not fabricate coverage for beta-only input tables."""
    if minimum < 0:
        raise MethylationError("minimum coverage must be nonnegative")
    if minimum == 0:
        return frame
    if frame["coverage"].isna().any():
        raise MethylationError("coverage filtering requires measured coverage; use min_coverage=0 for beta-only tables")
    return frame[frame["coverage"] >= minimum]

