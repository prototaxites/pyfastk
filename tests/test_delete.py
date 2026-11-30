import random

import pytest
from helpers import random_seq, write_fasta

from pyfastk import FastK

K = 11


@pytest.fixture
def db(tmp_path):
    """A dataset named ``db`` with a table and profiles, built from one random read."""
    rng = random.Random(3)
    seq = random_seq(rng, 150)
    fasta = write_fasta(tmp_path / "reads.fa", [seq])
    dataset = FastK.build(fasta, tmp_path / "db", k=K, table=True, profile=True)
    return dataset, seq


def _dataset_files(directory):
    return sorted(
        p.name for p in directory.iterdir() if p.name.startswith(("db.", ".db."))
    )


def test_delete_removes_every_file(db, tmp_path):
    dataset, _ = db
    assert _dataset_files(tmp_path)
    dataset.delete()
    assert _dataset_files(tmp_path) == []


def test_delete_only_selected_kinds(db, tmp_path):
    dataset, _ = db
    dataset.delete(hist=False, profile=False)
    assert (tmp_path / "db.hist").is_file()
    assert (tmp_path / "db.prof").is_file()
    assert not (tmp_path / "db.ktab").exists()
    assert not [n for n in _dataset_files(tmp_path) if "ktab" in n]


def test_delete_profile_only(db, tmp_path):
    dataset, _ = db
    dataset.delete(hist=False, ktab=False)
    assert (tmp_path / "db.hist").is_file()
    assert (tmp_path / "db.ktab").is_file()
    assert not (tmp_path / "db.prof").exists()
    assert not [n for n in _dataset_files(tmp_path) if "pidx" in n or "prof." in n]


def test_delete_is_idempotent(db):
    dataset, _ = db
    dataset.delete()
    dataset.delete()


def test_delete_missing_dataset_is_harmless(tmp_path):
    FastK(tmp_path / "nothing").delete()
    FastK(tmp_path / "no_such_dir" / "nothing").delete()


def test_delete_accepts_suffixed_path(db, tmp_path):
    FastK(tmp_path / "db.ktab").delete()
    assert _dataset_files(tmp_path) == []


def test_delete_without_directory_uses_cwd(db, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    FastK("db").delete()
    assert _dataset_files(tmp_path) == []


def test_delete_leaves_other_names_alone(db, tmp_path):
    dataset, _ = db
    other = [tmp_path / "dbx.hist", tmp_path / ".dbx.ktab.1", tmp_path / ".db.ktab.x"]
    for path in other:
        path.touch()
    dataset.delete()
    assert all(path.exists() for path in other)


def test_reads_fail_after_delete(db):
    dataset, seq = db
    kmer = seq[:K]
    assert dataset.get(kmer) is not None
    dataset.delete()
    with pytest.raises(FileNotFoundError):
        dataset.get(kmer)
    with pytest.raises(FileNotFoundError):
        list(dataset.items())
    with pytest.raises(FileNotFoundError):
        dataset.get_histogram()
    with pytest.raises(FileNotFoundError):
        dataset.kmer_size
