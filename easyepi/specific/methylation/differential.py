"""Exploratory replicated two-group comparison, optionally merged into regions."""
from __future__ import annotations

import argparse
from pathlib import Path

from easyepi.methylation import (
    differential_methylation,
    methylation_design_limits,
    read_methylation_table,
)
from easyepi.methylation_regions import call_dmrs, dmr_summary
from easyepi._runtime import add_project_args, prepare_run

#: The site table's p-value column is `pvalue`, and the corrected one is `padj`.
#: Region merging selects candidates on `padj` (a site-level FDR) but combines
#: the raw `pvalue` in Fisher's method: combining corrected values would correct
#: twice.
SITE_P_COLUMN = "pvalue"
SITE_Q_COLUMN = "padj"
SITE_DELTA_COLUMN = "delta_beta"


def main(argv=None) -> int:
    """Command-line entry point for this module."""
    parser = argparse.ArgumentParser(description="Easyepi methylation differential analysis")
    add_project_args(parser)
    parser.add_argument("--min-coverage", type=float, default=5)
    parser.add_argument(
        "--dmr", action="store_true",
        help="also merge neighbouring significant sites into regions "
             "(methylation_regions.tsv); off by default because the region test "
             "is Fisher over member sites, not a beta-binomial region model")
    parser.add_argument(
        "--dmr-max-gap", type=int, default=500,
        help="largest gap in bp between two significant sites of one region")
    parser.add_argument(
        "--dmr-min-sites", type=int, default=3,
        help="fewest member sites for a merged run to be reported as a region")
    parser.add_argument(
        "--dmr-alpha", type=float, default=0.05,
        help="FDR used both to select candidate sites and to call a region")
    parser.add_argument(
        "--dmr-rho", type=float, default=None,
        help="within-region correlation for the region null; omitted estimates "
             "it from the background sites, 0 gives the uncorrected Fisher test")
    args = parser.parse_args(argv)
    config, recorder = prepare_run(args, "METHYLATION-DIFFERENTIAL")
    with recorder as run:
        samples = [s for s in config.samples if s.methylation]
        if len(samples) < 2 or any(not s.group for s in samples):
            raise ValueError("methylation differential requires at least two samples with group")
        frames = [read_methylation_table(s.methylation) for s in samples]
        result = differential_methylation(frames, [s.sample_id for s in samples], [s.group for s in samples], args.min_coverage)
        out = Path(args.out)
        result.to_csv(out / "methylation_differential.tsv", sep="\t", index=False)
        groups = [s.group for s in samples]
        levels = list(dict.fromkeys(groups))
        per_group = {g: groups.count(g) for g in levels}
        limits = methylation_design_limits(
            per_group.get(levels[0], 0), per_group.get(levels[1], 0)
        )
        metrics = {
            "samples": len(samples),
            "rows": len(result),
            "output": str(out / "methylation_differential.tsv"),
            "design": limits,
            "significant": (
                int((result["padj"] < 0.05).sum()) if "padj" in result else 0
            ),
        }
        if args.dmr:
            regions = call_dmrs(
                result,
                p_column=SITE_P_COLUMN,
                select_column=SITE_Q_COLUMN,
                delta_column=SITE_DELTA_COLUMN,
                max_gap=args.dmr_max_gap,
                site_p_cutoff=args.dmr_alpha,
                region_p_cutoff=args.dmr_alpha,
                min_sites=args.dmr_min_sites,
                pool_rho=args.dmr_rho,
            )
            regions.to_csv(out / "methylation_regions.tsv", sep="\t", index=False)
            metrics["dmr"] = dmr_summary(regions)
            # The region test is not a region-level model, so which columns fed
            # it is part of the result: record it rather than leaving a reader to
            # infer the p-value convention from the code.
            metrics["dmr_parameters"] = {
                "max_gap": args.dmr_max_gap,
                "min_sites": args.dmr_min_sites,
                "alpha": args.dmr_alpha,
                "site_selection": SITE_Q_COLUMN,
                "fisher_input": SITE_P_COLUMN,
                "pool_rho": args.dmr_rho,
                "output": str(out / "methylation_regions.tsv"),
            }
            run.logger.info("Wrote methylation_regions.tsv (%d regions)", len(regions))
        run.set_metrics(**metrics)
        run.logger.info("Wrote methylation_differential.tsv")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
