"""Measure what the methylation statistics actually claim, under a null.

Two questions, both currently unanswered in the shipped code:

1. **Site level.** Under no true difference anywhere, what fraction of sites
   does the shipped test call at BH < 0.05? The docstring says Welch-on-logit
   "assumes the logit is roughly normal"; no number is given for what that
   assumption costs. The DSS beta-binomial port in this package is the
   comparison, because it models what is missing -- between-replicate
   overdispersion.

2. **Region level.** Fisher's method assumes the member sites are independent.
   Neighbouring CpGs are correlated, so claiming region p-values are
   "anti-conservative" is qualitative. This measures it: synthetic regions with
   realistic correlation and no mean difference, then the fraction of regions
   called.

Data are simulated with a beta-binomial: a shared site-level level plus
per-replicate overdispersion, which is the regime where a test that ignores
overdispersion is supposed to fail. Nothing here uses real data, because none
is available on this host; the point is the null calibration, which needs only
the generative model to be honest.

Run on the analysis host:
    python scripts/bench_methylation_calibration.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

OUT = Path("/data1/GaoLab/houoweibo/easyepi_work/validation_dmr_calib")

#: Reproducibility: one seed per regime, recorded in the output.
SEED = 20261202


def beta_binomial(rng, level: float, coverage: int, dispersion: float, n: int) -> tuple[np.ndarray, np.ndarray]:
    """n replicates at one site: (methylated, total) counts.

    `dispersion` is the beta-binomial overdispersion on the level scale: it is
    the extra variance a pooled binomial model does not have. 0 means the reads
    are binomial, which is the case the Wilcoxon/Welch tests are valid for.
    """
    total = np.full(n, coverage, dtype=float)
    if dispersion <= 0:
        p = np.full(n, level)
    else:
        # Beta with mean `level` and concentration chosen so var = dispersion*level*(1-level).
        k = (1.0 - dispersion) / dispersion
        a = max(level * k, 1e-9)
        b = max((1.0 - level) * k, 1e-9)
        p = rng.beta(a, b, n)
    return rng.binomial(total.astype(int), p).astype(float), total


def simulate_sites(rng, *, n_sites: int, n_per_group: int, coverage: int,
                   dispersion: float, level_lo: float = 0.05,
                   level_hi: float = 0.95) -> tuple[list, list, np.ndarray]:
    """Two groups of per-sample tables over shared sites, with NO true difference.

    Both groups draw their site levels from the same distribution, so every
    p-value should be uniform and no site should be called. Irregular spacing
    keeps DSS's genomic windows from collapsing onto a one-base grid.
    """
    import pandas as pd

    levels = rng.uniform(level_lo, level_hi, n_sites)
    positions = np.cumsum(rng.integers(1, 400, n_sites)) + 1000

    frames_a, frames_b = [], []
    for build in (frames_a, frames_b):
        for _ in range(n_per_group):
            meth = np.empty(n_sites)
            for i, lvl in enumerate(levels):
                meth[i] = beta_binomial(rng, lvl, coverage, dispersion, 1)[0][0]
            tot = np.full(n_sites, float(coverage))
            build.append(
                pd.DataFrame(
                    {
                        "chrom": "chr1",
                        "start": positions,
                        "end": positions + 1,
                        "beta": np.divide(meth, tot, out=np.zeros(n_sites), where=tot > 0),
                        "coverage": tot,
                    }
                )
            )
    return frames_a, frames_b, positions


def site_null(dispersion: float, *, n_per_group: int = 3, coverage: int = 30,
              n_sites: int = 2000) -> dict:
    """How many sites does `differential_methylation` call with nothing there?"""
    from easyepi.methylation import differential_methylation

    rng = np.random.default_rng(SEED)
    frames_a, frames_b, _ = simulate_sites(
        rng, n_sites=n_sites, n_per_group=n_per_group, coverage=coverage,
        dispersion=dispersion)
    frames = frames_a + frames_b
    ids = [f"a{i}" for i in range(n_per_group)] + [f"b{i}" for i in range(n_per_group)]
    groups = ["ctrl"] * n_per_group + ["case"] * n_per_group
    out = differential_methylation(frames, ids, groups, min_coverage=1)
    tested = out["pvalue"].notna().sum()
    return {
        "dispersion": dispersion,
        "replicates_per_group": n_per_group,
        "coverage": coverage,
        "sites_tested": int(tested),
        "sites_bh_lt_0.05": int((out["padj"] < 0.05).sum()),
        "fdr_at_bh_0.05": float((out["padj"] < 0.05).mean()),
        "fraction_p_below_0.05": float((out["pvalue"] < 0.05).mean()),
    }


def fisher_correlation_cost(*, n_sites: int, rho: float, trials: int = 20000,
                            seed: int = 7) -> dict:
    """Region-level error rate, uncorrected and Satterthwaite-corrected.

    The subtlety that a first attempt gets wrong: to test Fisher's independence
    assumption you must keep every site's *marginal* null correct while adding
    correlation. Adding a shared offset to z-scores does not do that -- it
    inflates the marginal variance, so the p-values are no longer uniform and the
    run measures how many sites beat 0.05, not Fisher's cost. A correlated
    multivariate normal with unit diagonal does do it: each site is N(0, 1) on its
    own, so each p is exactly uniform under the null, and only their joint
    distribution differs from independence. ``site_p_below_0.05`` is reported as
    the control that the marginals really are uniform.

    ``rho`` is estimated by the package's own :func:`estimate_pooled_rho` on the
    background half of the draw, and the error rate is measured on the other half,
    so the estimate is not scored on the data that produced it.
    """
    from scipy import stats

    from easyepi.methylation_regions import estimate_pooled_rho, satterthwaite_scale

    cov = np.full((n_sites, n_sites), rho)
    np.fill_diagonal(cov, 1.0)
    cov = cov + np.eye(n_sites) * 1e-12
    chol = np.linalg.cholesky(cov)

    rng = np.random.default_rng(seed)
    z = rng.standard_normal((trials, n_sites)) @ chol.T
    p = 2.0 * stats.norm.sf(np.abs(z))
    stat = -2.0 * np.log(np.clip(p, 1e-300, 1.0)).sum(axis=1)

    half = trials // 2
    # Pooled rho from one half, error rate on the other: no double dipping.
    rho_hat = estimate_pooled_rho(z[:half])
    a, nu = satterthwaite_scale(rho_hat, n_sites)

    uncorrected = stats.chi2.sf(stat[half:], 2 * n_sites)
    corrected = stats.chi2.sf(stat[half:] / a, nu)
    return {
        "k": n_sites,
        "rho": rho,
        "trials": trials,
        "rho_hat": round(float(rho_hat), 4),
        "site_p_below_0.05": float((p < 0.05).mean()),
        "site_p_is_uniform": bool(abs((p < 0.05).mean() - 0.05) < 0.01),
        "fraction_region_p_below_0.05_uncorrected": float((uncorrected < 0.05).mean()),
        "fraction_region_p_below_0.05_corrected": float((corrected < 0.05).mean()),
        "expected_if_independent": 0.05,
    }


def fisher_independence_control(*, n_sites: int = 6, trials: int = 20000) -> dict:
    """rho = 0 must reproduce the nominal 0.05, or the harness itself is wrong.

    A calibration number is worth nothing without a case where it must come out
    nominal. Both the uncorrected and the corrected statistic have to pass here;
    a correction that does not degrade to Fisher under independence is adjusting
    for something that is not there.
    """
    result = fisher_correlation_cost(n_sites=n_sites, trials=trials, rho=0.0)
    result["gate_nominal"] = bool(
        abs(result["fraction_region_p_below_0.05_uncorrected"] - 0.05) < 0.015
        and abs(result["fraction_region_p_below_0.05_corrected"] - 0.05) < 0.02)
    return result


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    report: dict = {"seed": SEED, "site_null": [], "fisher": []}

    # dispersion 0 is the regime the shipped tests assume; 0.01/0.05 are what
    # real bisulfite data look like.
    for disp in (0.0, 0.01, 0.05):
        site = site_null(disp)
        report["site_null"].append(site)
        print(f"site null  dispersion={disp:<5} "
              f"fdr@BH0.05={site['fdr_at_bh_0.05']:.4f}  "
              f"P(p<0.05)={site['fraction_p_below_0.05']:.4f}  "
              f"n={site['sites_tested']}")

    print(f"\n{'k':>3} {'rho':>5} {'rho_hat':>8} {'uncorrected':>12} {'corrected':>10}")
    for k in (3, 6, 10):
        for rho in (0.0, 0.1, 0.3, 0.6, 0.9):
            fish = fisher_correlation_cost(n_sites=k, rho=rho)
            report["fisher"].append(fish)
            print(f"{k:>3} {rho:>5} {fish['rho_hat']:>8.3f} "
                  f"{fish['fraction_region_p_below_0.05_uncorrected']:>12.4f} "
                  f"{fish['fraction_region_p_below_0.05_corrected']:>10.4f}")

    path = OUT / "calibration.json"
    path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"\nreport: {path}")
    # The control rows are the rho=0 ones, one per k.
    controls = [f for f in report["fisher"] if f["rho"] == 0.0]
    gate = all(
        abs(f["fraction_region_p_below_0.05_uncorrected"] - 0.05) < 0.015
        and abs(f["fraction_region_p_below_0.05_corrected"] - 0.05) < 0.02
        for f in controls
    )
    print(f"\nrho=0 control: {'PASS' if gate else 'FAIL'} "
          f"({len(controls)} cells, both statistics must sit at 0.05)")
    if not gate:
        print("FAIL: a rho=0 cell is not nominal; the rho>0 numbers are not "
              "interpretable until this passes")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
