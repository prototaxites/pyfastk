import itertools

import pytest
from helpers import HAP1_K, SYNTH_K, canonical, canonical_counts, clone_db, db_files

from pyfastk import FastK


def test_kmers_match_brute_force(hap1_db, hap1_counts):
    assert dict(hap1_db.iter_kmers()) == hap1_counts


def test_kmer_count_literal(hap1_db):
    assert len(list(hap1_db.iter_kmers())) == 74189


def test_items_are_kmer_str_and_int_count(hap1_db):
    for item in hap1_db.iter_kmers():
        assert isinstance(item, tuple) and len(item) == 2
        kmer, count = item
        assert type(kmer) is str and type(count) is int
        assert len(kmer) == HAP1_K
        assert set(kmer) <= set("acgt")
        assert count > 0


def test_kmers_are_sorted_and_unique(hap1_db):
    kmers = [kmer for kmer, _ in hap1_db.iter_kmers()]
    assert kmers == sorted(kmers)
    assert len(set(kmers)) == len(kmers)


def test_kmers_are_canonical(hap1_db):
    assert all(kmer == canonical(kmer) for kmer, _ in hap1_db.iter_kmers())


def test_first_kmer_literal(hap1_db):
    assert next(iter(hap1_db.iter_kmers())) == ("aaaaaaaaaaaaaaaaaaaaa", 6)


def test_synthetic_table_matches_brute_force(synth):
    kmers = dict(synth.db.iter_kmers())
    assert kmers == canonical_counts(synth.seqs, SYNTH_K)
    assert all(len(kmer) == SYNTH_K for kmer in kmers)


def test_iterator_is_lazy_and_repeatable(hap1_db, hap1_counts):
    it = hap1_db.iter_kmers()
    assert iter(it) is it
    first = next(it)
    assert first == min(hap1_counts.items())
    rest = dict(itertools.chain([first], it))
    assert rest == hap1_counts
    assert dict(hap1_db.iter_kmers()) == hap1_counts


def test_missing_table_raises_on_call(tmp_path, hap1_base):
    hist_only = clone_db(hap1_base, tmp_path / "hist_only")
    for f in db_files(hist_only):
        if ".ktab" in f.name:
            f.unlink()
    with pytest.raises(FileNotFoundError):
        FastK(hist_only).iter_kmers()


@pytest.mark.parametrize("part", [1, -1], ids=["first_part", "last_part"])
def test_missing_table_part_raises_on_call(tmp_path, hap1_base, part):
    db = clone_db(hap1_base, tmp_path / "parts")
    parts = sorted(p for p in db_files(db) if ".ktab." in p.name)
    assert len(parts) > 1
    parts[part].unlink()
    with pytest.raises(FileNotFoundError):
        FastK(db).iter_kmers()
