"""Shared project parsing and run initialization for independent scripts."""
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any

from easyepi.logging_utils import RunRecorder, setup_logging
from easyepi.project import (ProjectConfig, load_project, project_inputs,
                              validate_project, write_inputs_tsv)
from easyepi._plots import add_figure_args, selected_formats


def add_project_args(parser: argparse.ArgumentParser, *, require_project: bool = True) -> None:
    """Add the shared project/output/threads arguments to a parser."""
    parser.add_argument("--project", required=require_project, help="Project TOML or TSV sample manifest")
    parser.add_argument("--out", required=True, help="Output directory")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--no-check-files", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--verbose", action="store_true")
    parser.add_argument("--log-file", default=None)
    parser.add_argument("--quiet", action="store_true")
    add_provenance_args(parser)
    add_figure_args(parser)


def add_provenance_args(parser: Any) -> None:
    """Add the switches that turn manifest hashing on.

    Both are off by default. Hashing is IO the caller may not want, and a
    project can name a multi-gigabyte BAM; the limit keeps the opt-in safe.
    """
    parser.add_argument(
        "--hash-inputs", action="store_true", dest="hash_inputs",
        help="record a SHA-256 for every input file in status.json")
    parser.add_argument(
        "--hash-outputs", action="store_true", dest="hash_outputs",
        help="record a SHA-256 for every output file in status.json")
    parser.add_argument(
        "--hash-limit-mb", type=int, default=4096, dest="hash_limit_mb",
        help="skip hashing files larger than this many MB (default 4096)")


def prepare_run(args: Any, module: str) -> tuple[ProjectConfig, RunRecorder]:
    """Resolve the project, write provenance and return an open RunRecorder."""
    out = Path(args.out)
    logger = setup_logging(module, out, verbose=args.verbose, quiet=args.quiet, log_file=args.log_file)
    config = load_project(args.project)
    validate_project(config, check_files=not args.no_check_files)
    if args.threads < 1:
        raise ValueError("threads must be positive")
    config.defaults.update({"threads": args.threads, "seed": args.seed})
    config.write_resolved(out)
    write_inputs_tsv(config, out)
    if args.dry_run:
        with RunRecorder(module, out, logger, render_figures=False) as run:
            run.set_metrics(dry_run=True, samples=len(config.samples))
        raise SystemExit(0)
    run = RunRecorder(module, out, logger, figure_formats=selected_formats(args))
    _apply_hash_args(run, args, config)
    return config, run


def _apply_hash_args(run: RunRecorder, args: Any, config: ProjectConfig) -> None:
    """Honour --hash-inputs/--hash-outputs/--hash-limit-mb on a fresh recorder."""
    if getattr(args, "hash_inputs", False):
        limit = _hash_limit_bytes(args)
        run.note_inputs([row["path"] for row in project_inputs(config)],
                        limit_bytes=limit)
    if getattr(args, "hash_outputs", False):
        run.hash_outputs()


def _hash_limit_bytes(args: Any) -> int | None:
    """Bytes from --hash-limit-mb; None means no limit for a non-positive value."""
    mb = int(getattr(args, "hash_limit_mb", 0) or 0)
    return mb * 1024 * 1024 if mb > 0 else None

