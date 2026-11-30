import os
import random
from types import SimpleNamespace

import pytest
from helpers import canonical_counts, histogram_of, random_seq, write_fasta

from pyfastk import FastK, HistogramOutput, Logex

K = 11
LETTERS = "abcdefg"


@pytest.fixture(scope="module")
def tables(tmp_path_factory):
    """Seven tables of random reads with k = K, named a to g."""
    dir_ = tmp_path_factory.mktemp("logex_tables")
    rng = random.Random(5)
    seqs = [random_seq(rng, 150) for _ in LETTERS]
    dbs = []
    for letter, seq in zip(LETTERS, seqs):
        fasta = write_fasta(dir_ / f"{letter}.fa", [seq])
        dbs.append(FastK.build(fasta, dir_ / letter, k=K, table=True))
    return SimpleNamespace(seqs=seqs, dbs=dbs)


def _names(directory):
    return sorted(p.name for p in directory.iterdir())


def test_sum_of_two_tables(tables, tmp_path):
    result = Logex(tmp_path / "sum", "a |+ b", tables.dbs[0], tables.dbs[1])
    assert isinstance(result, FastK)
    assert result.kmer_size == K
    assert dict(result.items()) == canonical_counts(tables.seqs[:2], K)


def test_seven_tables(tables, tmp_path):
    result = Logex(tmp_path / "all", " |+ ".join(LETTERS), *tables.dbs)
    assert dict(result.items()) == canonical_counts(tables.seqs, K)


def test_output_name_without_directory_goes_to_cwd(tables, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    result = Logex("sum", "a |+ b", tables.dbs[0], tables.dbs[1])
    assert result._path == "sum"
    assert (tmp_path / "sum.ktab").is_file()
    assert dict(result.items()) == canonical_counts(tables.seqs[:2], K)


def test_output_name_with_directory(tables, tmp_path):
    (tmp_path / "sub").mkdir()
    result = Logex(tmp_path / "sub" / "sum", "a |+ b", tables.dbs[0], tables.dbs[1])
    assert result._path == str(tmp_path / "sub" / "sum")
    assert dict(result.items()) == canonical_counts(tables.seqs[:2], K)


def test_output_path_must_not_contain_equals(tables, tmp_path):
    (tmp_path / "run=1").mkdir()
    with pytest.raises(ValueError, match="must not contain '='"):
        Logex(tmp_path / "run=1" / "sum", "a |+ b", tables.dbs[0], tables.dbs[1])
    assert not (tmp_path / "run=1" / "sum.ktab").exists()


def test_output_accepts_path_object(tables, tmp_path):
    result = Logex(tmp_path / "p", "a |+ b", tables.dbs[0], tables.dbs[1])
    assert result._path == str(tmp_path / "p")
    assert (tmp_path / "p.ktab").is_file()


def test_output_accepts_bytes(tables, tmp_path):
    result = Logex(os.fsencode(tmp_path / "q"), "a |+ b", tables.dbs[0], tables.dbs[1])
    assert result._path == str(tmp_path / "q")
    assert (tmp_path / "q.ktab").is_file()


def test_existing_output_is_overwritten(tables, tmp_path):
    name = tmp_path / "out"
    Logex(name, "a |+ b", tables.dbs[0], tables.dbs[1])
    result = Logex(name, "a |+ b", tables.dbs[0], tables.dbs[2])
    assert dict(result.items()) == canonical_counts([tables.seqs[0], tables.seqs[2]], K)


def test_histogram_and_table(tables, tmp_path):
    counts = canonical_counts(tables.seqs[:2], K)
    result = Logex(
        tmp_path / "h",
        "a |+ b",
        tables.dbs[0],
        tables.dbs[1],
        hist=HistogramOutput.HISTOGRAM_AND_TABLE,
    )
    assert (tmp_path / "h.hist").is_file()
    assert result.histogram() == histogram_of(counts)
    assert dict(result.items()) == counts


def test_only_histogram_writes_no_table(tables, tmp_path):
    counts = canonical_counts(tables.seqs[:2], K)
    result = Logex(
        tmp_path / "h",
        "a |+ b",
        tables.dbs[0],
        tables.dbs[1],
        hist=HistogramOutput.ONLY_HISTOGRAM,
    )
    assert _names(tmp_path) == ["h.hist"]
    assert result.histogram() == histogram_of(counts)
    with pytest.raises(FileNotFoundError):
        list(result.items())


def test_none_writes_no_histogram(tables, tmp_path):
    Logex(
        tmp_path / "t",
        "a |+ b",
        tables.dbs[0],
        tables.dbs[1],
        hist=HistogramOutput.NONE,
    )
    assert not (tmp_path / "t.hist").exists()
    assert (tmp_path / "t.ktab").is_file()


def test_hist_accepts_enum_value_string(tables, tmp_path):
    Logex(
        tmp_path / "h",
        "a |+ b",
        tables.dbs[0],
        tables.dbs[1],
        hist="histogram_and_table",
    )
    assert (tmp_path / "h.hist").is_file()
    assert (tmp_path / "h.ktab").is_file()


def test_default_hist_is_histogram_and_table(tables, tmp_path):
    Logex(tmp_path / "d", "a |+ b", tables.dbs[0], tables.dbs[1])
    assert (tmp_path / "d.hist").is_file()
    assert (tmp_path / "d.ktab").is_file()


def test_expression_must_not_contain_equals(tables, tmp_path):
    with pytest.raises(ValueError, match="must not contain '='"):
        Logex(tmp_path / "x", "x=a |+ b", tables.dbs[0], tables.dbs[1])


def test_output_name_must_not_be_empty(tables):
    with pytest.raises(ValueError, match="output name is empty"):
        Logex("", "a |+ b", tables.dbs[0], tables.dbs[1])


def test_output_name_must_not_start_with_dash(tables, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ValueError, match="must not start with '-'"):
        Logex("-x", "a |+ b", tables.dbs[0], tables.dbs[1])


def test_output_must_be_a_path(tables):
    with pytest.raises(TypeError, match="output must be a path"):
        Logex(1, "a", tables.dbs[0])


def test_expression_must_be_str(tables, tmp_path):
    with pytest.raises(TypeError, match="expression must be a str"):
        Logex(tmp_path / "x", 1, tables.dbs[0])


def test_table_count_limits(tables, tmp_path):
    with pytest.raises(ValueError, match="1 to 7"):
        Logex(tmp_path / "x", "a")
    with pytest.raises(ValueError, match="1 to 7"):
        Logex(tmp_path / "x", "a", *([tables.dbs[0]] * 8))


def test_tables_must_be_fastk(tables, tmp_path):
    with pytest.raises(TypeError, match="FastK"):
        Logex(tmp_path / "x", "a", str(tables.dbs[0]._path))


def test_bad_hist_value(tables, tmp_path):
    with pytest.raises(ValueError):
        Logex(tmp_path / "x", "a", tables.dbs[0], hist="bogus")


def test_tables_must_share_k(tables, tmp_path):
    rng = random.Random(9)
    fasta = write_fasta(tmp_path / "other.fa", [random_seq(rng, 150)])
    other = FastK.build(fasta, tmp_path / "other", k=K + 2, table=True)
    with pytest.raises(ValueError, match="k-mer sizes"):
        Logex(tmp_path / "x", "a |+ b", tables.dbs[0], other)


def test_table_without_ktab_raises(tables, tmp_path):
    rng = random.Random(10)
    fasta = write_fasta(tmp_path / "hist.fa", [random_seq(rng, 150)])
    hist_only = FastK.build(fasta, tmp_path / "hist", k=K)
    with pytest.raises(FileNotFoundError):
        Logex(tmp_path / "x", "a |+ b", tables.dbs[0], hist_only)


def test_missing_output_directory_raises(tables, tmp_path):
    with pytest.raises(FileNotFoundError, match="output directory"):
        Logex(tmp_path / "nodir" / "x", "a |+ b", tables.dbs[0], tables.dbs[1])


def test_output_cannot_be_an_input_table(tables):
    target = tables.dbs[0]
    with pytest.raises(ValueError, match="input table"):
        Logex(target._path, "a |+ b", target, tables.dbs[1])
    assert dict(target.items()) == canonical_counts([tables.seqs[0]], K)


def test_logex_failure_raises_runtime_error(tables, tmp_path):
    with pytest.raises(RuntimeError, match="Logex failed"):
        Logex(tmp_path / "x", "a &", tables.dbs[0])
    with pytest.raises(RuntimeError, match="Logex failed"):
        Logex(tmp_path / "x", "a", tables.dbs[0], tables.dbs[1])


def test_stale_outputs_are_removed(tables, tmp_path):
    name = tmp_path / "s"
    Logex(
        name,
        "a |+ b",
        tables.dbs[0],
        tables.dbs[1],
        hist=HistogramOutput.HISTOGRAM_AND_TABLE,
    )
    (tmp_path / ".s.ktab.99").touch()
    Logex(name, "a |+ b", tables.dbs[0], tables.dbs[2], hist=HistogramOutput.NONE)
    assert not (tmp_path / "s.hist").exists()
    assert not (tmp_path / ".s.ktab.99").exists()
    assert dict(FastK(name).items()) == canonical_counts(
        [tables.seqs[0], tables.seqs[2]], K
    )


def test_profile_file_is_kept(tables, tmp_path):
    (tmp_path / "p.prof").write_bytes(b"")
    Logex(tmp_path / "p", "a |+ b", tables.dbs[0], tables.dbs[1])
    assert (tmp_path / "p.prof").is_file()


@pytest.mark.parametrize("threads", [1, 3])
def test_threads_do_not_change_result(tables, tmp_path, threads):
    Logex(tmp_path / "t", "a |+ b", tables.dbs[0], tables.dbs[1], threads=threads)
    assert dict(FastK(tmp_path / "t").items()) == canonical_counts(tables.seqs[:2], K)


def test_threads_must_be_positive(tables, tmp_path):
    with pytest.raises(RuntimeError, match="Logex failed"):
        Logex(tmp_path / "t", "a |+ b", tables.dbs[0], tables.dbs[1], threads=0)
