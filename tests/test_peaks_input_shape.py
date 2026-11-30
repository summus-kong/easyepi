"""--binarize peaks must not silently use the folded rule on BED input.

The flag carries ChromHMM's name, so a user expects BinarizeBed's semantics: one
bin per interval. Folding a BED through the bedGraph reader marked every
overlapped bin instead, which on a 1200 bp peak at 200 bp resolution is 7x too
many bins before the model is fitted.
"""
import gzip

import pytest

from easyepi.histone_states_cli import _looks_like_bedgraph


def _write(path, lines, gz=False):
    opener = gzip.open if gz else open
    with opener(path, "wt", encoding="utf-8") as fh:
        fh.write("".join(l + "\n" for l in lines))


def test_bed_with_named_peak_is_not_bedgraph(tmp_path):
    p = tmp_path / "a.bed"
    _write(p, ["chr1\t100\t200\tpeak_1\t0\t+"])
    assert _looks_like_bedgraph(p) is False


def test_bed_with_dot_name_is_not_bedgraph(tmp_path):
    p = tmp_path / "a.bed"
    _write(p, ["chr1\t100\t200\t.\t0\t+"])
    assert _looks_like_bedgraph(p) is False


def test_bedgraph_is_recognised(tmp_path):
    p = tmp_path / "a.bg"
    _write(p, ["chr1\t100\t200\t1.0"])
    assert _looks_like_bedgraph(p) is True


def test_three_column_bed_is_not_bedgraph(tmp_path):
    p = tmp_path / "a.bed"
    _write(p, ["chr1\t100\t200"])
    assert _looks_like_bedgraph(p) is False


def test_gzip_bedgraph_is_recognised(tmp_path):
    p = tmp_path / "a.bg.gz"
    _write(p, ["chr1\t100\t200\t2.5"], gz=True)
    assert _looks_like_bedgraph(p) is True


def test_headers_and_blank_lines_are_skipped(tmp_path):
    p = tmp_path / "a.bg"
    _write(p, ["track name=x", "", "# comment", "chr1\t100\t200\t0.7"])
    assert _looks_like_bedgraph(p) is True


def test_empty_file_is_not_bedgraph(tmp_path):
    p = tmp_path / "a.bed"
    _write(p, [])
    assert _looks_like_bedgraph(p) is False
