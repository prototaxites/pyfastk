import itertools

import pytest
from helpers import HAP1_K, SYNTH_K, canonical, canonical_counts, clone_db, db_files

from pyfastk import FastK


def test_kmers_match_brute_force(hap1_db, hap1_counts):
    assert dict(hap1_db.items()) == hap1_counts


def test_kmer_count_literal(hap1_db):
    assert len(list(hap1_db.items())) == 74189


def test_items_are_kmer_str_and_int_count(hap1_db):
    for item in hap1_db.items():
        assert isinstance(item, tuple) and len(item) == 2
        kmer, count = item
        assert type(kmer) is str and type(count) is int
        assert len(kmer) == HAP1_K
        assert set(kmer) <= set("acgt")
        assert count > 0


def test_kmers_are_sorted_and_unique(hap1_db):
    kmers = [kmer for kmer, _ in hap1_db.items()]
    assert kmers == sorted(kmers)
    assert len(set(kmers)) == len(kmers)


def test_kmers_are_canonical(hap1_db):
    assert all(kmer == canonical(kmer) for kmer, _ in hap1_db.items())


def test_first_kmer_literal(hap1_db):
    assert next(iter(hap1_db.items())) == ("aaaaaaaaaaaaaaaaaaaaa", 6)


def test_synthetic_table_matches_brute_force(synth):
    kmers = dict(synth.db.items())
    assert kmers == canonical_counts(synth.seqs, SYNTH_K)
    assert all(len(kmer) == SYNTH_K for kmer in kmers)


def test_items_view_is_streaming_and_repeatable(hap1_db, hap1_counts):
    view = hap1_db.items()
    expected = sorted(hap1_counts.items())
    assert list(view) == expected
    assert list(view) == expected
    it = iter(view)
    first = next(it)
    assert first == min(hap1_counts.items())
    rest = dict(itertools.chain([first], it))
    assert rest == hap1_counts
    assert dict(hap1_db.items()) == hap1_counts


def test_items_view_len_and_membership(hap1_db, hap1_counts):
    view = hap1_db.items()
    assert len(view) == len(hap1_db) == len(hap1_counts)
    kmer, count = min(hap1_counts.items())
    assert (kmer, count) in view
    assert (kmer, count + 1) not in view


@pytest.mark.parametrize("bad", ["acgt", "n" * HAP1_K, 1, None])
def test_items_view_membership_is_false_for_invalid_keys(hap1_db, bad):
    assert (bad, 1) not in hap1_db.items()


def test_missing_table_raises_on_call(tmp_path, hap1_base):
    hist_only = clone_db(hap1_base, tmp_path / "hist_only", drop=(".ktab",))
    with pytest.raises(FileNotFoundError):
        FastK(hist_only).items()


@pytest.mark.parametrize("part", [1, -1], ids=["first_part", "last_part"])
def test_missing_table_part_raises_on_call(tmp_path, hap1_base, part):
    db = clone_db(hap1_base, tmp_path / "parts")
    parts = sorted(p for p in db_files(db) if ".ktab." in p.name)
    assert len(parts) > 1
    parts[part].unlink()
    with pytest.raises(FileNotFoundError):
        FastK(db).items()


def test_iter_yields_kmers_in_sorted_order(hap1_db, hap1_counts):
    kmers = list(hap1_db)
    assert kmers == sorted(hap1_counts)
    assert all(type(kmer) is str for kmer in kmers)


def test_iter_checks_files_on_call(tmp_path, hap1_base):
    hist_only = clone_db(hap1_base, tmp_path / "iter_hist_only", drop=(".ktab",))
    with pytest.raises(FileNotFoundError):
        iter(FastK(hist_only))


def test_len_is_number_of_distinct_kmers(hap1_db, hap1_counts):
    assert len(hap1_db) == len(hap1_counts) == 74189


def test_len_matches_items(synth):
    assert len(synth.db) == len(dict(synth.db.items()))


def test_keys_match_items(hap1_db, hap1_counts):
    keys = hap1_db.keys()
    assert len(keys) == len(hap1_counts)
    assert list(keys) == sorted(hap1_counts)
    assert min(hap1_counts) in keys


def test_dict_of_fastk_matches_items(synth):
    assert dict(synth.db) == dict(synth.db.items())


def test_len_falls_back_to_histogram_without_table(tmp_path, hap1_base, hap1_counts):
    hist_only = clone_db(hap1_base, tmp_path / "len_hist_only", drop=(".ktab",))
    assert len(FastK(hist_only)) == len(hap1_counts) == 74189


def test_len_raises_without_table_or_histogram(tmp_path, hap1_base):
    bare = clone_db(hap1_base, tmp_path / "len_bare", drop=(".ktab", ".hist"))
    with pytest.raises(FileNotFoundError):
        len(FastK(bare))


def test_keys_check_table_on_call(tmp_path, hap1_base):
    hist_only = clone_db(hap1_base, tmp_path / "keys_hist_only", drop=(".ktab",))
    with pytest.raises(FileNotFoundError):
        FastK(hist_only).keys()


def test_truthiness_does_not_read_table(tmp_path, hap1_base):
    hist_only = clone_db(hap1_base, tmp_path / "bool_hist_only", drop=(".ktab",))
    assert bool(FastK(hist_only)) is True


def test_values_match_items(hap1_db, hap1_counts):
    values = hap1_db.values()
    assert len(values) == len(hap1_counts)
    assert list(values) == [count for _, count in sorted(hap1_counts.items())]


def test_keys_and_values_zip_to_items(hap1_db):
    assert list(zip(hap1_db.keys(), hap1_db.values())) == list(hap1_db.items())


def test_max_count_is_in_values(synth):
    counts = canonical_counts(synth.seqs, SYNTH_K)
    assert max(counts.values()) in synth.db.values()


def test_values_checks_table_on_call(tmp_path, hap1_base):
    hist_only = clone_db(hap1_base, tmp_path / "values_hist_only", drop=(".ktab",))
    with pytest.raises(FileNotFoundError):
        len(FastK(hist_only).values())
    with pytest.raises(FileNotFoundError):
        FastK(hist_only).values()


def test_values_contains_hit_and_miss(hap1_db, hap1_counts):
    assert max(hap1_counts.values()) in hap1_db.values()
    assert -1 not in hap1_db.values()
