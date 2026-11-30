"""End-to-end check of `easyepi.specific.methylation.differential --dmr` on real files.

This is not a unit test: it writes the per-sample tables, runs the real entry
point, and reads back what landed on disk. The point is to see the region table
and the recorded parameters as a user would, and to confirm the switches bite.

Run on the analysis host:
    python scripts/verify_dmr_cli.py
"""
from __future__ import annotations

import json
import sys
import tempfile
from pathlib import Path

import numpy as np

#: Import the tree this script lives in, not whatever `easyepi` an editable
#: install resolves to. The workstation's install points at a different
#: checkout, so an unqualified import would measure that checkout instead.
REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

#: Six CpG sites, 50 bp apart, in coordinate order on chr1.
SITES = [1000 + 50 * i for i in range(6)]


def write_table(path: Path, betas, coverage: float = 100.0) -> Path:
    lines = ["chrom\tstart\tend\tbeta\tcoverage"]
    lines += [
        f"chr1\t{start}\t{start + 1}\t{beta:.4f}\t{coverage}"
        for start, beta in zip(SITES, betas)
    ]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def make_project(root: Path, ctrl_beta, case_beta, n: int = 3) -> Path:
    """Write n tables per group and the project that points at them."""
    root.mkdir(parents=True, exist_ok=True)
    rows = []
    for group, values in (("ctrl", ctrl_beta), ("case", case_beta)):
        for i in range(n):
            # A little jitter so the within-group variance is not exactly zero:
            # a zero-variance group takes the degenerate branch of the test,
            # which is a different behaviour from the one under examination.
            betas = [float(np.clip(v + 0.01 * (i - 1), 0.0, 1.0)) for v in values]
            table = write_table(root / f"{group}{i}.tsv", betas)
            rows += [
                "[[samples]]",
                f"sample_id = '{group}{i}'",
                "assay = 'methylation'",
                f"methylation = '{table.name}'",
                f"group = '{group}'",
            ]
    project = root / "project.toml"
    project.write_text("\n".join(rows) + "\n", encoding="utf-8")
    return project


def run(project: Path, out: Path, *extra: str) -> int:
    from easyepi.specific.methylation.differential import main

    argv = ["--project", str(project), "--out", str(out),
            "--no-check-files", "--min-coverage", "5", "--no-figures", *extra]
    return main(argv)


def metrics(out: Path) -> dict:
    payload = json.loads((out / "metrics.json").read_text(encoding="utf-8"))
    return {"rows": payload["rows"], "significant": payload["significant"],
            "dmr": payload.get("dmr"), "params": payload.get("dmr_parameters")}


def region_lines(out: Path) -> list[str]:
    path = out / "methylation_regions.tsv"
    return path.read_text(encoding="utf-8").strip().splitlines() if path.exists() else []


def main() -> int:
    root = Path(tempfile.mkdtemp(prefix="dmr_cli_"))
    gates: dict[str, bool] = {}
    report: dict = {}

    # --- 1. a change spread over all six neighbouring sites ----------------
    flat_ctrl = [0.05] * len(SITES)
    flat_case = [0.95] * len(SITES)
    project = make_project(root / "all", flat_ctrl, flat_case)
    out = root / "all_out"
    gates["run_exit_zero"] = run(project, out, "--dmr") == 0
    gates["site_table_written"] = (out / "methylation_differential.tsv").exists()
    lines = region_lines(out)
    gates["region_table_written"] = bool(lines)
    if lines:
        header = lines[0].split("\t")
        gates["region_schema"] = header == [
            "chrom", "start", "end", "n_sites", "mean_delta",
            "region_p", "q_value", "direction", "called"]
        row = dict(zip(header, lines[1].split("\t"))) if len(lines) > 1 else {}
        gates["one_region_covering_all_sites"] = (
            len(lines) == 2
            and int(row.get("n_sites", 0)) == len(SITES)
            and int(row.get("start", -1)) == SITES[0]
            and int(row.get("end", -1)) == SITES[-1] + 1)
        gates["region_is_called_hyper"] = (
            row.get("direction") == "hyper" and row.get("called") == "True")
        report["all_sites_region"] = row
    report["all_sites_metrics"] = metrics(out)

    # --- 2. the switch is off by default -----------------------------------
    out_plain = root / "plain"
    gates["plain_run_exit_zero"] = run(project, out_plain) == 0
    gates["no_region_table_without_flag"] = not (
        out_plain / "methylation_regions.tsv").exists()
    gates["no_dmr_metrics_without_flag"] = metrics(out_plain)["dmr"] is None

    # --- 3. a gap of 0 cannot bridge 50 bp, so no run of 3 forms -----------
    out_gap = root / "gap0"
    gates["gap_run_exit_zero"] = run(project, out_gap, "--dmr",
                                     "--dmr-max-gap", "0") == 0
    gates["gap0_yields_header_only"] = len(region_lines(out_gap)) == 1
    report["gap0_metrics"] = metrics(out_gap)

    # --- 4. a change on exactly two neighbouring sites ---------------------
    # `--dmr-min-sites` decides this, so both settings must be exercised: the
    # same data must be no region at 3 and one region at 2.
    two_site_case = [0.05] * len(SITES)
    two_site_case[2:4] = [0.95, 0.95]
    project_two = make_project(root / "two", flat_ctrl, two_site_case)
    out_strict = root / "two_strict"
    gates["two_site_exit_zero"] = run(project_two, out_strict, "--dmr") == 0
    gates["two_sites_below_min_sites_is_no_region"] = len(region_lines(out_strict)) == 1
    out_loose = root / "two_loose"
    gates["two_site_loose_exit_zero"] = run(
        project_two, out_loose, "--dmr", "--dmr-min-sites", "2") == 0
    loose = region_lines(out_loose)
    gates["two_sites_at_min_sites_2_is_one_region"] = len(loose) == 2
    if len(loose) == 2:
        report["two_site_region"] = dict(
            zip(loose[0].split("\t"), loose[1].split("\t")))

    # --- 5. one replicate per group is refused -----------------------------
    project_small = make_project(root / "small", flat_ctrl, flat_case, n=1)
    try:
        run(project_small, root / "small_out", "--dmr")
    except Exception as exc:  # noqa: BLE001 - the message is the gate
        gates["one_replicate_refused"] = "replicate" in str(exc).lower()
        report["one_replicate_message"] = str(exc)
    else:
        gates["one_replicate_refused"] = False

    print("gates:")
    for name, ok in gates.items():
        print(f"  {'PASS' if ok else 'FAIL'}  {name}")
    print("\nobserved:")
    print(json.dumps(report, indent=2, default=str))
    print(f"\nwork dir: {root}")
    return 0 if all(gates.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
