import random
from types import SimpleNamespace

import pytest
from helpers import (
    HAP1,
    HAP1_K,
    REPEAT_K,
    SYNTH_K,
    canonical_counts,
    random_seq,
    read_fasta,
    write_fasta,
)

from pyfastk import FastK


@pytest.fixture(scope="session")
def hap1_seq():
    seqs = read_fasta(HAP1)
    assert len(seqs) == 1
    return seqs[0]


@pytest.fixture(scope="session")
def hap1_counts(hap1_seq):
    return canonical_counts([hap1_seq], HAP1_K)


@pytest.fixture(scope="session")
def hap1_base(tmp_path_factory):
    return tmp_path_factory.mktemp("hap1") / "hap1"


@pytest.fixture(scope="session")
def hap1_db(hap1_base):
    return FastK.build(HAP1, hap1_base, k=HAP1_K, table=True, profile=True)


@pytest.fixture(scope="session")
def synth(tmp_path_factory):
    """Three random reads of length 300, 50 and 10 (shorter than k)."""
    rng = random.Random(1)
    seqs = [random_seq(rng, n) for n in (300, 50, 10)]
    dir_ = tmp_path_factory.mktemp("synth")
    fasta = write_fasta(dir_ / "synth.fa", seqs)
    db = FastK.build(fasta, dir_ / "synth", k=SYNTH_K, table=True, profile=True)
    return SimpleNamespace(seqs=seqs, fasta=fasta, db=db, k=SYNTH_K)


@pytest.fixture(scope="session")
def repeat(tmp_path_factory):
    """A 50 bp unit repeated 1500 times as a single read (75 kb)."""
    rng = random.Random(7)
    seq = random_seq(rng, 50) * 1500
    dir_ = tmp_path_factory.mktemp("repeat")
    fasta = write_fasta(dir_ / "repeat.fa", [seq])
    db = FastK.build(fasta, dir_ / "repeat", k=REPEAT_K, table=True, profile=True)
    return SimpleNamespace(seq=seq, fasta=fasta, db=db, k=REPEAT_K)
