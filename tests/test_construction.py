import os
from pathlib import Path

import pytest
from helpers import HAP1_K, clone_db

from pyfastk import FastK


def test_constructor_does_no_io(tmp_path):
    db = FastK(tmp_path / "does" / "not" / "exist")
    assert isinstance(db, FastK)


@pytest.mark.parametrize(
    "convert", [str, Path, os.fsencode], ids=["str", "pathlib", "bytes"]
)
def test_accepts_str_path_and_bytes(hap1_base, hap1_db, convert):
    db = FastK(convert(hap1_base))
    assert db.kmer_size == HAP1_K
    assert db.histogram() == hap1_db.histogram()


@pytest.mark.parametrize("suffix", [".hist", ".ktab", ".prof"])
def test_strips_trailing_suffix(hap1_base, hap1_db, suffix):
    db = FastK(str(hap1_base) + suffix)
    assert db.kmer_size == HAP1_K
    assert db.histogram() == hap1_db.histogram()
    assert list(db.items()) == list(hap1_db.items())


@pytest.mark.parametrize("suffix", [".hist", ".ktab", ".prof"])
def test_kmer_size_from_single_file(hap1_base, tmp_path, suffix):
    dst_dir = tmp_path / "only"
    dst_dir.mkdir()
    (dst_dir / ("only" + suffix)).write_bytes(
        Path(str(hap1_base) + suffix).read_bytes()
    )
    assert FastK(dst_dir / "only").kmer_size == HAP1_K


@pytest.mark.parametrize("suffix", ["", ".hist", ".ktab", ".prof"])
def test_basename_strips_directory_and_suffix(tmp_path, suffix):
    assert FastK(tmp_path / ("sample" + suffix)).basename == "sample"


def test_kmer_size_without_any_file_raises(tmp_path):
    with pytest.raises(FileNotFoundError):
        FastK(tmp_path / "missing").kmer_size


def test_kmer_size_with_truncated_file_raises(tmp_path):
    (tmp_path / "bad.hist").write_bytes(b"\x01\x00")
    with pytest.raises(ValueError, match="truncated"):
        FastK(tmp_path / "bad").kmer_size


def test_truncated_profile_stub_raises(hap1_base, tmp_path):
    base = clone_db(hap1_base, tmp_path / "trunc")
    Path(str(base) + ".prof").write_bytes(b"\x01\x00")
    with pytest.raises(ValueError, match="truncated"):
        FastK(base).profiles()


def test_truncated_table_stub_raises(hap1_base, tmp_path):
    base = clone_db(hap1_base, tmp_path / "trunc")
    Path(str(base) + ".ktab").write_bytes(b"\x01\x00")
    with pytest.raises(ValueError, match="truncated"):
        FastK(base).items()


def test_star_import_succeeds():
    exec("from pyfastk import *", {})
