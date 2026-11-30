import struct
import warnings

import pytest
from helpers import (
    REPEAT_K,
    canonical_counts,
    expected_window,
    histogram_of,
    instance_histogram_of,
)

from pyfastk import FastK

HAP1_HISTOGRAM = {
    1: 72271,
    2: 1505,
    6: 5,
    7: 8,
    8: 39,
    9: 87,
    10: 133,
    11: 93,
    12: 20,
    13: 3,
    19: 2,
    20: 1,
    21: 1,
    28: 9,
    29: 10,
    30: 2,
}
STORED_HIGH = 32767


def test_full_histogram_matches_brute_force(hap1_db, hap1_counts):
    assert hap1_db.get_histogram() == histogram_of(hap1_counts)


def test_full_histogram_literal(hap1_db):
    assert hap1_db.get_histogram() == HAP1_HISTOGRAM


def test_histogram_has_int_keys_and_positive_int_values(hap1_db):
    hist = hap1_db.get_histogram()
    assert all(type(c) is int and type(n) is int and n > 0 for c, n in hist.items())


def test_instance_histogram_matches_brute_force(hap1_db, hap1_counts):
    assert hap1_db.get_histogram(instances=True) == instance_histogram_of(hap1_counts)


def test_instance_total_is_kmer_positions(hap1_db, hap1_seq):
    total = sum(hap1_db.get_histogram(instances=True).values())
    assert total == len(hap1_seq) - 21 + 1


@pytest.mark.parametrize("low, high", [(2, 10), (3, 20), (1, 5)])
def test_window(hap1_db, hap1_counts, low, high):
    expected = expected_window(histogram_of(hap1_counts), low, high)
    assert hap1_db.get_histogram(low=low, high=high) == expected


def test_window_literal(hap1_db):
    assert hap1_db.get_histogram(low=2, high=10) == {
        2: 73776,
        6: 5,
        7: 8,
        8: 39,
        9: 87,
        10: 274,
    }


def test_high_only_window(hap1_db, hap1_counts):
    expected = expected_window(histogram_of(hap1_counts), 1, 10)
    assert hap1_db.get_histogram(high=10) == expected


def test_low_only_window(hap1_db, hap1_counts):
    expected = expected_window(histogram_of(hap1_counts), 2, STORED_HIGH)
    assert hap1_db.get_histogram(low=2) == expected


def test_instance_window(hap1_db, hap1_counts):
    expected = expected_window(instance_histogram_of(hap1_counts), 2, 10)
    result = hap1_db.get_histogram(low=2, high=10, instances=True)
    assert result == expected
    assert result[2] == 75281
    assert result[10] == 3313


@pytest.mark.parametrize("low, high", [(0, 10), (2, 40000), (10, 2)])
def test_window_outside_stored_range_raises(hap1_db, low, high):
    with pytest.raises(ValueError, match="must lie within"):
        hap1_db.get_histogram(low=low, high=high)


def test_genescope_matches_full_histogram_when_no_high_counts(hap1_db):
    assert hap1_db.get_histogram(genescope=True) == hap1_db.get_histogram()


def test_genescope_high_entry_on_repeat(repeat):
    hist = histogram_of(canonical_counts([repeat.seq], REPEAT_K))
    assert repeat.db.get_histogram() == hist

    instances_at_or_above_1000 = sum(c * n for c, n in hist.items() if c >= 1000)
    assert repeat.db.get_histogram(genescope=True) == {
        1000: instances_at_or_above_1000 // 1000
    }


def test_genescope_forces_low_to_one(hap1_db):
    with pytest.warns(UserWarning, match=r"forces low to 1 \(got 5\)"):
        result = hap1_db.get_histogram(low=5, genescope=True)
    assert result == hap1_db.get_histogram(genescope=True)


def test_genescope_forces_high_to_1000(hap1_db):
    with pytest.warns(UserWarning, match=r"forces high to at least 1000 \(got 500\)"):
        result = hap1_db.get_histogram(high=500, genescope=True)
    assert result == hap1_db.get_histogram(genescope=True)


def test_genescope_defaults_do_not_warn(hap1_db):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        hap1_db.get_histogram(genescope=True)


def test_genescope_rejects_instances(hap1_db):
    with pytest.raises(ValueError, match="genescope requires unique counts"):
        hap1_db.get_histogram(genescope=True, instances=True)


def test_genescope_default_high_clamps_to_stored_high(tmp_path):
    # Hand-written .hist with stored range [1, 500], laid out as Load_Histogram reads it:
    # kmer, low, high, ilowcnt, ihighcnt, then counts[low..high].
    header = struct.pack("=iiiqq", 21, 1, 500, 0, 12000)
    counts = struct.pack("=500q", *range(1, 501))
    (tmp_path / "short.hist").write_bytes(header + counts)

    expected = {c: c for c in range(1, 500)}
    expected[500] = 12000 // 500
    assert FastK(tmp_path / "short").get_histogram(genescope=True) == expected


def test_missing_histogram_raises(tmp_path):
    with pytest.raises(FileNotFoundError):
        FastK(tmp_path / "nothing").get_histogram()
