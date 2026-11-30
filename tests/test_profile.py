from pathlib import Path

import pytest
from helpers import (
    HAP1_K,
    REPEAT_K,
    SYNTH_K,
    canonical_counts,
    clone_db,
    db_files,
    expected_profile,
)

from pyfastk import FastK


def test_single_read_profile_matches_brute_force(hap1_db, hap1_seq, hap1_counts):
    profiles = list(hap1_db.iter_profile())
    assert [read_id for read_id, _ in profiles] == [0]
    assert profiles[0][1] == expected_profile(hap1_seq, hap1_counts, HAP1_K)


def test_single_read_profile_length_literal(hap1_db):
    ((_, values),) = hap1_db.iter_profile()
    assert len(values) == 79775


def test_read_ids_and_lengths_follow_read_order(synth):
    profiles = list(synth.db.iter_profile())
    assert [read_id for read_id, _ in profiles] == [0, 1, 2]
    assert [len(values) for _, values in profiles] == [290, 40, 0]


def test_each_read_matches_brute_force(synth):
    counts = canonical_counts(synth.seqs, SYNTH_K)
    for (_, values), seq in zip(synth.db.iter_profile(), synth.seqs):
        assert values == expected_profile(seq, counts, SYNTH_K)


def test_long_read_matches_brute_force(repeat):
    ((read_id, values),) = repeat.db.iter_profile()
    assert read_id == 0
    assert len(values) == len(repeat.seq) - REPEAT_K + 1
    counts = canonical_counts([repeat.seq], REPEAT_K)
    assert values == expected_profile(repeat.seq, counts, REPEAT_K)


def test_profile_types(synth):
    for read_id, values in synth.db.iter_profile():
        assert type(read_id) is int
        assert type(values) is list
        assert all(type(v) is int for v in values)


def test_iterator_is_lazy_and_repeatable(synth):
    it = synth.db.iter_profile()
    assert iter(it) is it
    first = next(it)
    assert first[0] == 0
    assert [first] + list(it) == list(synth.db.iter_profile())


def test_missing_profile_raises_on_call(tmp_path, hap1_base):
    db = clone_db(hap1_base, tmp_path / "no_prof")
    Path(str(db) + ".prof").unlink()
    with pytest.raises(FileNotFoundError):
        FastK(db).iter_profile()


@pytest.mark.parametrize("kind", ["prof", "pidx"])
def test_missing_profile_part_raises_on_call(tmp_path, hap1_base, kind):
    db = clone_db(hap1_base, tmp_path / "parts")
    (part,) = [p for p in db_files(db) if p.name.startswith(f".{db.name}.{kind}.")]
    part.unlink()
    with pytest.raises(FileNotFoundError):
        FastK(db).iter_profile()
