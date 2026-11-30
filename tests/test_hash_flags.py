"""The hash switches must reach the recorder on the path most commands take.

`cli.main` builds its own RunRecorder for qc/normalize/annotate/motifs/... and
calls `args.func(args)` directly. That path does not go through prepare_run, so
it needs its own wiring; these tests pin that wiring without needing a BAM.

Measured before the fix: `easyepi qc --hash-inputs` produced
`provenance.inputs == None`, because nothing on that path consulted the flags.

Contract of RunRecorder, which these tests assert against:
  _inputs          list[str] of declared paths, digested in finish()
  _hash_inputs     set by note_inputs()
  _hash_outputs    set by hash_outputs()
  note_inputs() returns None
"""
import argparse

from easyepi.cli import _apply_hash_args
from easyepi.logging_utils import RunRecorder, setup_logging


def _recorder(tmp_path):
    logger = setup_logging("test", tmp_path, verbose=False, quiet=True, log_file=None)
    return RunRecorder("test", tmp_path, logger, render_figures=False)


def _args(**kwargs):
    base = dict(hash_inputs=False, hash_outputs=False, hash_limit_mb=0,
                bam=None, bigwig=None, peak=None, genome=None, annotation=None)
    base.update(kwargs)
    return argparse.Namespace(**base)


def test_flags_off_means_no_work(tmp_path):
    """Without the switches the recorder must not declare any inputs."""
    rec = _recorder(tmp_path)
    _apply_hash_args(rec, _args())
    assert rec._inputs == []
    assert rec._hash_inputs is False
    assert rec._hash_outputs is False


def test_inputs_declared_when_flag_given(tmp_path):
    bam = tmp_path / "sample.bam"
    bam.write_bytes(b"not a real bam")
    rec = _recorder(tmp_path)
    _apply_hash_args(rec, _args(hash_inputs=True, bam=str(bam)))
    assert rec._inputs == [str(bam)]
    assert rec._hash_inputs is True


def test_output_hash_flag_reaches_recorder(tmp_path):
    rec = _recorder(tmp_path)
    _apply_hash_args(rec, _args(hash_outputs=True))
    assert rec._hash_outputs is True


def test_limit_is_forwarded_as_bytes(tmp_path):
    """--hash-limit-mb travels to the recorder as a byte cap."""
    bam = tmp_path / "big.bam"
    bam.write_bytes(b"x" * 64)
    rec = _recorder(tmp_path)
    _apply_hash_args(rec, _args(hash_inputs=True, hash_limit_mb=1, bam=str(bam)))
    assert rec._input_hash_limit == 1024 * 1024


def test_zero_means_unlimited(tmp_path):
    """An explicit 0 disables the cap rather than skipping everything."""
    bam = tmp_path / "a.bam"
    bam.write_bytes(b"x" * 64)
    rec = _recorder(tmp_path)
    _apply_hash_args(rec, _args(hash_inputs=True, hash_limit_mb=0, bam=str(bam)))
    assert rec._input_hash_limit is None


def test_parser_default_is_4096_mb(tmp_path):
    """The shipped default cap is 4 GiB; a larger file is skipped with a reason.

    This is the value `add_provenance_args` installs, and docs/commands/qc.md
    reports it. Pinning it here keeps the doc and the parser from drifting.
    """
    from easyepi.cli import build_parser

    parser = build_parser()
    subs = [a for a in parser._actions if getattr(a, "choices", None)][0]
    qc = subs.choices["qc"]
    default = next(a.default for a in qc._actions if a.dest == "hash_limit_mb")
    assert default == 4096


def test_multiple_input_kinds_collected(tmp_path):
    bam = tmp_path / "s.bam"; bam.write_bytes(b"a")
    bw = tmp_path / "s.bw"; bw.write_bytes(b"b")
    rec = _recorder(tmp_path)
    _apply_hash_args(rec, _args(hash_inputs=True, bam=str(bam), bigwig=str(bw)))
    assert sorted(rec._inputs) == sorted([str(bam), str(bw)])


def test_list_valued_bam_expands(tmp_path):
    a = tmp_path / "a.bam"; a.write_bytes(b"a")
    b = tmp_path / "b.bam"; b.write_bytes(b"b")
    rec = _recorder(tmp_path)
    _apply_hash_args(rec, _args(hash_inputs=True, bam=[str(a), str(b)]))
    assert len(rec._inputs) == 2


def test_duplicate_paths_are_deduplicated(tmp_path):
    a = tmp_path / "a.bam"; a.write_bytes(b"a")
    rec = _recorder(tmp_path)
    _apply_hash_args(rec, _args(hash_inputs=True, bam=[str(a), str(a)]))
    assert rec._inputs == [str(a)]


def test_digest_matches_hashlib(tmp_path):
    """The digest written for an input must be the file's real SHA-256."""
    import hashlib
    from easyepi import provenance

    f = tmp_path / "x.bam"
    payload = b"hello world"
    f.write_bytes(payload)
    got = provenance.digest_files([str(f)], limit_bytes=None)[str(f)]
    assert got["sha256"] == hashlib.sha256(payload).hexdigest()
    assert got["size"] == len(payload)


def test_over_limit_reports_reason_not_silence(tmp_path):
    """A file above the cap is recorded with an explicit reason."""
    from easyepi import provenance

    f = tmp_path / "y.bam"
    f.write_bytes(b"x" * 100)
    got = provenance.digest_files([str(f)], limit_bytes=10)[str(f)]
    assert got.get("error") == "skipped_too_large"
    assert got["size"] == 100


def test_missing_file_becomes_error_entry(tmp_path):
    """A vanished input must not raise; it becomes an error record."""
    from easyepi import provenance

    gone = tmp_path / "gone.bam"
    got = provenance.digest_files([str(gone)])[str(gone)]
    assert got["error"] == "not_found"
