import itertools
import random

import pytest
from helpers import (
    HAP1_K,
    SYNTH_K,
    canonical,
    canonical_counts,
    clone_db,
    db_files,
    kmers_of,
    random_seq,
    revcomp,
    write_fasta,
)

from pyfastk import FastK


def absent_kmer(counts, k, seed=3):
    rng = random.Random(seed)
    return next(
        kmer
        for kmer in (random_seq(rng, k) for _ in range(1000))
        if canonical(kmer) not in counts
    )


def test_get_matches_items_on_hap1(hap1_db):
    for kmer, count in list(hap1_db.items())[::97]:
        assert hap1_db.get(kmer) == count
        assert hap1_db[kmer] == count


def test_getitem_matches_items_on_synth(synth):
    counts = dict(synth.db.items())
    assert {kmer: synth.db[kmer] for kmer in counts} == counts


def test_lookup_accepts_either_orientation(synth):
    counts = dict(synth.db.items())
    for kmer, count in counts.items():
        assert synth.db[revcomp(kmer)] == count


def test_lookup_is_case_insensitive(synth):
    kmer, count = next(iter(synth.db.items()))
    assert synth.db[kmer.upper()] == count
    assert synth.db.get(kmer.capitalize()) == count


def test_absent_kmer_returns_default_or_raises(synth):
    counts = dict(synth.db.items())
    kmer = absent_kmer(counts, SYNTH_K)
    assert synth.db.get(kmer) is None
    assert synth.db.get(kmer, -1) == -1
    with pytest.raises(KeyError):
        synth.db[kmer]


def test_repeated_lookups_are_stable(synth):
    counts = dict(synth.db.items())
    kmer = next(iter(counts))
    for _ in range(3):
        assert synth.db[kmer] == counts[kmer]
    absent = absent_kmer(counts, SYNTH_K)
    assert synth.db.get(absent) is None
    assert synth.db[kmer] == counts[kmer]


@pytest.mark.parametrize("bad", ["acgt", "a" * (SYNTH_K + 1), ""])
def test_wrong_length_raises_value_error(synth, bad):
    with pytest.raises(ValueError):
        synth.db.get(bad)


def test_non_acgt_raises_value_error(synth):
    with pytest.raises(ValueError):
        synth.db["a" * (SYNTH_K - 1) + "n"]
    with pytest.raises(ValueError):
        synth.db["a" * (SYNTH_K - 1) + "\u0130"]


@pytest.mark.parametrize("bad", [1, None, b"a" * SYNTH_K])
def test_non_str_raises_type_error(synth, bad):
    with pytest.raises(TypeError):
        synth.db[bad]


def test_cut_off_treats_low_counts_as_absent(hap1_db, hap1_counts):
    kmer, count = next((k, c) for k, c in hap1_counts.items() if c > 1)
    assert hap1_db.get(kmer, cut_off=count) == count
    assert hap1_db.get(kmer, cut_off=count + 1) is None
    assert hap1_db.get(kmer, -1, cut_off=count + 1) == -1


@pytest.mark.parametrize("cut_off", [0, -1])
def test_cut_off_below_one_raises(synth, cut_off):
    kmer = next(iter(dict(synth.db.items())))
    with pytest.raises(ValueError):
        synth.db.get(kmer, cut_off=cut_off)


def test_lookup_does_not_disturb_iteration(hap1_db, hap1_counts):
    it = hap1_db.items()
    head = [next(it) for _ in range(100)]
    for kmer, count in head:
        assert hap1_db[kmer] == count
    rest = dict(it)
    assert dict(head) | rest == hap1_counts


def test_contains_matches_membership(synth):
    counts = dict(synth.db.items())
    kmer = next(iter(counts))
    assert kmer in synth.db
    assert kmer.upper() in synth.db
    assert revcomp(kmer) in synth.db
    assert absent_kmer(counts, SYNTH_K) not in synth.db


def test_contains_rejects_invalid_input(synth):
    with pytest.raises(ValueError):
        "ACGT" in synth.db
    with pytest.raises(TypeError):
        0 in synth.db


def test_missing_table_raises_on_lookup(tmp_path, hap1_base):
    hist_only = clone_db(hap1_base, tmp_path / "hist_only", drop=(".ktab",))
    with pytest.raises(FileNotFoundError):
        FastK(hist_only).get("a" * HAP1_K)


def test_missing_table_part_raises_on_lookup(tmp_path, hap1_base):
    db = clone_db(hap1_base, tmp_path / "parts")
    parts = sorted(p for p in db_files(db) if ".ktab." in p.name)
    assert len(parts) > 1
    parts[0].unlink()
    with pytest.raises(FileNotFoundError):
        FastK(db).get("a" * HAP1_K)


def test_rebuild_under_same_basename_is_seen(tmp_path):
    rng = random.Random(11)
    first = [random_seq(rng, 60)]
    second = [random_seq(rng, 60)]
    base = tmp_path / "db"
    FastK.build(write_fasta(tmp_path / "first.fa", first), base, k=SYNTH_K, table=True)
    db = FastK(base)
    old = kmers_of(first[0], SYNTH_K)[0]
    assert db[old] == canonical_counts(first, SYNTH_K)[canonical(old)]

    FastK.build(
        write_fasta(tmp_path / "second.fa", second), base, k=SYNTH_K, table=True
    )
    expected = canonical_counts(second, SYNTH_K)
    for kmer, count in itertools.islice(expected.items(), 50):
        assert db[kmer] == count
