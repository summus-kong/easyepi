"""The `--dmr` switch on `easyepi.specific.methylation.differential`.

The wiring has three things that can silently go wrong and are pinned here:

  * the site table spells the p-value column `pvalue`, not `p_value`, so a
    caller that relied on `call_dmrs`'s default would raise on every run;
  * candidate selection uses the site-level `padj`, while Fisher combines the
    raw `pvalue` -- recording which column did which is part of the output;
  * with `--dmr` absent, no region table appears. The region test is Fisher over
    member sites, not a beta-binomial region model, so it is opt-in.
"""
from __future__ import annotations

import json
from pathlib import Path

from easyepi.specific.methylation.differential import main

GROUPS = ["ctrl", "ctrl", "ctrl", "case", "case", "case"]


def _write_table(path: Path, betas: list[float], cov: float = 100.0) -> Path:
    rows = ["chrom\tstart\tend\tbeta\tcoverage"]
    rows += [
        f"chr1\t{1000 + 50 * i}\t{1001 + 50 * i}\t{beta}\t{cov}"
        for i, beta in enumerate(betas)
    ]
    path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return path


def _project(tmp_path: Path) -> Path:
    """Six samples, three per group, over the same CpG sites.

    The controls sit near 0.05 and the cases near 0.95 at every site, so all of
    them are candidates for merging and a region must be called.
    """
    ctrl = [0.05, 0.06, 0.04, 0.05, 0.06, 0.04]
    case = [0.95, 0.94, 0.96, 0.95, 0.94, 0.96]
    lines = []
    for i, group in enumerate(GROUPS):
        table = _write_table(
            tmp_path / f"{group}{i}.tsv",
            ctrl if group == "ctrl" else case,
        )
        lines += [
            "[[samples]]",
            f"sample_id = '{group}{i}'",
            "assay = 'methylation'",
            f"methylation = '{table.name}'",
            f"group = '{group}'",
        ]
    project = tmp_path / "project.toml"
    project.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return project


def _run(tmp_path: Path, *extra: str) -> Path:
    out = tmp_path / "out"
    argv = ["--project", str(_project(tmp_path)), "--out", str(out),
            "--no-check-files", "--min-coverage", "5", "--no-figures", *extra]
    assert main(argv) == 0
    return out


def test_dmr_is_off_by_default(tmp_path):
    out = _run(tmp_path)
    assert (out / "methylation_differential.tsv").exists()
    assert not (out / "methylation_regions.tsv").exists()
    metrics = json.loads((out / "metrics.json").read_text(encoding="utf-8"))
    assert "dmr" not in metrics


def test_dmr_writes_a_region_table_and_records_its_parameters(tmp_path):
    out = _run(tmp_path, "--dmr", "--dmr-min-sites", "3", "--dmr-max-gap", "500")
    regions = out / "methylation_regions.tsv"
    assert regions.exists()

    header = regions.read_text(encoding="utf-8").splitlines()[0].split("\t")
    assert header == ["chrom", "start", "end", "n_sites", "mean_delta",
                      "region_p", "q_value", "direction", "called"]

    metrics = json.loads((out / "metrics.json").read_text(encoding="utf-8"))
    params = metrics["dmr_parameters"]
    # The site table's column is `pvalue`; using the module default would raise,
    # so these two fields are what make the run reproducible.
    assert params["site_selection"] == "padj"
    assert params["fisher_input"] == "pvalue"
    assert params["max_gap"] == 500 and params["min_sites"] == 3
    assert metrics["dmr"]["correction"] == "BH"
    # The correction the run applied has to be visible in the metrics, together
    # with the correlation it estimated -- neither is recoverable from the table.
    assert "pooled_rho" in metrics["dmr"]
    assert "Satterthwaite" in metrics["dmr"]["null_correction"]
    assert "not equivalent to DSS" in metrics["dmr"]["limits"]


def test_the_called_region_covers_the_separated_sites(tmp_path):
    out = _run(tmp_path, "--dmr")
    lines = (out / "methylation_regions.tsv").read_text(encoding="utf-8").splitlines()
    assert len(lines) == 2, lines          # header + exactly one region
    fields = dict(zip(lines[0].split("\t"), lines[1].split("\t")))
    assert fields["chrom"] == "chr1"
    assert int(fields["n_sites"]) == 6
    assert int(fields["start"]) == 1000 and int(fields["end"]) == 1251
    assert fields["direction"] == "hyper"
    assert fields["called"] == "True"


def test_a_gap_too_large_to_bridge_yields_no_region(tmp_path):
    """`--dmr-max-gap 0` must not merge sites 50 bp apart: the flag has to bite."""
    out = _run(tmp_path, "--dmr", "--dmr-max-gap", "0")
    lines = (out / "methylation_regions.tsv").read_text(encoding="utf-8").splitlines()
    assert len(lines) == 1, lines          # header only, no merged run of 3
