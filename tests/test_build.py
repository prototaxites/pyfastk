import gzip
import os
import random
import subprocess
from pathlib import Path

import pytest
from helpers import (
    HAP1,
    HAP1_K,
    SYNTH_K,
    canonical,
    canonical_counts,
    expected_profile,
    histogram_of,
    homopolymer_compress,
    kmers_of,
    make_script,
    random_seq,
    write_fasta,
    write_fastq,
)

from pyfastk import FastK, _fastk


def _bundled(name):
    return Path(_fastk.__file__).parent / "bin" / name


def _with_path_first(monkeypatch, directory):
    monkeypatch.setenv("PATH", f"{directory}{os.pathsep}{os.environ.get('PATH', '')}")


def test_bundled_binaries_are_present():
    for name in ("FastK", "Fastrm", "Logex"):
        assert _bundled(name).is_file()
        assert os.access(_bundled(name), os.X_OK)


def test_histogram_only_by_default(tmp_path):
    db = FastK.build(HAP1, tmp_path / "hist_only", k=HAP1_K)
    assert isinstance(db, FastK)
    assert sorted(p.name for p in tmp_path.iterdir()) == ["hist_only.hist"]
    assert db.kmer_size == HAP1_K


def test_default_k_is_40(tmp_path, hap1_seq):
    db = FastK.build(HAP1, tmp_path / "default_k")
    assert db.kmer_size == 40
    assert sum(db.histogram(instances=True).values()) == len(hap1_seq) - 40 + 1


def test_table_flag_writes_only_table(tmp_path, hap1_counts):
    db = FastK.build(HAP1, tmp_path / "table", k=HAP1_K, table=True)
    assert dict(db.items()) == hap1_counts
    with pytest.raises(FileNotFoundError):
        db.profiles()


def test_profile_flag_writes_only_profile(tmp_path):
    db = FastK.build(HAP1, tmp_path / "prof", k=HAP1_K, profile=True)
    assert len(list(db.profiles())) == 1
    with pytest.raises(FileNotFoundError):
        db.items()


def test_output_suffix_is_stripped(tmp_path, hap1_counts):
    FastK.build(HAP1, tmp_path / "x.ktab", k=HAP1_K, table=True)
    names = sorted(p.name for p in tmp_path.iterdir())
    assert "x.hist" in names
    assert not any("ktab.hist" in name for name in names)
    assert dict(FastK(tmp_path / "x.hist").items()) == hap1_counts


@pytest.mark.parametrize("k", [5, 11, 21, 31, 40, 60])
def test_k_values(tmp_path, hap1_seq, k):
    db = FastK.build(HAP1, tmp_path / f"k{k}", k=k, table=True)
    assert db.kmer_size == k
    assert dict(db.items()) == canonical_counts([hap1_seq], k)


@pytest.mark.parametrize("k", [0, 1])
def test_invalid_k_raises(tmp_path, k):
    with pytest.raises(RuntimeError, match="FastK failed"):
        FastK.build(HAP1, tmp_path / "bad", k=k)


SOURCE_FORMS = {
    "str": str,
    "path": lambda p: p,
    "bytes": os.fsencode,
    "list_of_str": lambda p: [str(p)],
    "list_of_path": lambda p: [p],
    "tuple": lambda p: (p,),
    "generator": lambda p: (q for q in [p]),
}


@pytest.mark.parametrize("form", SOURCE_FORMS.values(), ids=list(SOURCE_FORMS))
def test_source_forms(tmp_path, form, hap1_counts):
    db = FastK.build(form(HAP1), tmp_path / "src", k=HAP1_K, table=True)
    assert dict(db.items()) == hap1_counts
    assert db.histogram() == histogram_of(hap1_counts)


def test_multiple_sources_are_combined(tmp_path):
    rng = random.Random(3)
    seqs_a = [random_seq(rng, n) for n in (120, 60)]
    seqs_b = [random_seq(rng, n) for n in (90, 30)]
    a = write_fasta(tmp_path / "a.fa", seqs_a)
    b = write_fasta(tmp_path / "b.fa.gz", seqs_b, gz=True)
    db = FastK.build([a, b], tmp_path / "multi", k=SYNTH_K, table=True, profile=True)

    all_seqs = seqs_a + seqs_b
    counts = canonical_counts(all_seqs, SYNTH_K)
    assert dict(db.items()) == counts
    profiles = list(db.profiles())
    assert [read_id for read_id, _ in profiles] == [0, 1, 2, 3]
    for (_, values), seq in zip(profiles, all_seqs):
        assert values == expected_profile(seq, counts, SYNTH_K)


def test_gzip_matches_plain(tmp_path, synth):
    plain = write_fasta(tmp_path / "reads.fa", synth.seqs)
    gzipped = write_fasta(tmp_path / "reads.fa.gz", synth.seqs, gz=True)
    kwargs = dict(k=SYNTH_K, table=True, profile=True)
    from_plain = FastK.build(plain, tmp_path / "plain", **kwargs)
    from_gz = FastK.build(gzipped, tmp_path / "gz", **kwargs)
    assert list(from_gz.items()) == list(from_plain.items())
    assert list(from_gz.profiles()) == list(from_plain.profiles())


def test_empty_source_list_raises(tmp_path):
    with pytest.raises(ValueError, match="at least one source"):
        FastK.build([], tmp_path / "none", k=HAP1_K)


def test_missing_source_raises_before_running(tmp_path):
    with pytest.raises(FileNotFoundError, match="missing.fasta"):
        FastK.build([HAP1, tmp_path / "missing.fasta"], tmp_path / "out", k=HAP1_K)
    assert list(tmp_path.iterdir()) == []


def test_non_sequence_file_raises(tmp_path):
    junk = tmp_path / "junk.txt"
    junk.write_text("this is not a sequence file\n")
    with pytest.raises(RuntimeError, match="FastK failed"):
        FastK.build(junk, tmp_path / "out", k=HAP1_K)


def test_missing_output_directory_raises(tmp_path):
    with pytest.raises(RuntimeError, match="FastK failed"):
        FastK.build(HAP1, tmp_path / "no_such_dir" / "out", k=HAP1_K)


def test_missing_tmpdir_raises(tmp_path):
    with pytest.raises(RuntimeError, match="FastK failed"):
        FastK.build(HAP1, tmp_path / "out", k=HAP1_K, tmpdir=tmp_path / "no_such_dir")


def test_homopolymer_compression(tmp_path):
    rng = random.Random(5)
    seqs = [random_seq(rng, 330)]
    fasta = write_fasta(tmp_path / "hp.fa", seqs)
    db = FastK.build(fasta, tmp_path / "hp", k=SYNTH_K, table=True, compress=True)

    counts = dict(db.items())
    assert counts == canonical_counts([homopolymer_compress(s) for s in seqs], SYNTH_K)
    assert len(counts) < len(canonical_counts(seqs, SYNTH_K))
    assert all(a != b for kmer in counts for a, b in zip(kmer, kmer[1:]))


@pytest.mark.parametrize("threads, memory", [(1, 1), (2, 2)])
def test_threads_and_memory(tmp_path, synth, threads, memory):
    db = FastK.build(
        synth.fasta,
        tmp_path / "tm",
        k=SYNTH_K,
        table=True,
        threads=threads,
        memory=memory,
    )
    assert dict(db.items()) == canonical_counts(synth.seqs, SYNTH_K)


def test_tmpdir_is_accepted(tmp_path, synth):
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    db = FastK.build(
        synth.fasta, tmp_path / "tmpd", k=SYNTH_K, table=True, tmpdir=scratch
    )
    assert dict(db.items()) == canonical_counts(synth.seqs, SYNTH_K)


def test_rebuild_overwrites_existing_output(tmp_path, hap1_counts):
    FastK.build(HAP1, tmp_path / "again", k=HAP1_K, table=True)
    db = FastK.build(HAP1, tmp_path / "again", k=HAP1_K, table=True)
    assert dict(db.items()) == hap1_counts


def test_two_databases_share_a_directory(tmp_path, hap1_counts, synth):
    a = FastK.build(HAP1, tmp_path / "a", k=HAP1_K, table=True)
    b = FastK.build(synth.fasta, tmp_path / "b", k=SYNTH_K, table=True)
    assert a.kmer_size == HAP1_K
    assert b.kmer_size == SYNTH_K
    assert dict(a.items()) == hap1_counts
    assert dict(b.items()) == canonical_counts(synth.seqs, SYNTH_K)


def test_fastk_on_path_is_ignored(tmp_path, monkeypatch, hap1_counts):
    fake = tmp_path / "fakebin"
    make_script(fake / "FastK", "echo 'fake FastK' >&2\nexit 99")
    _with_path_first(monkeypatch, fake)
    db = FastK.build(HAP1, tmp_path / "out", k=HAP1_K, table=True)
    assert dict(db.items()) == hap1_counts


def test_bundled_fastrm_is_used_for_cleanup(tmp_path, monkeypatch):
    fake = tmp_path / "fakebin"
    marker = tmp_path / "fake_fastrm_ran"
    make_script(fake / "Fastrm", f'touch "{marker}"')

    # Control: the bundled FastK calls Fastrm by name on its error path, so a
    # Fastrm first on PATH is picked up when FastK is run directly.
    env = dict(os.environ, PATH=f"{fake}{os.pathsep}{os.environ.get('PATH', '')}")
    subprocess.run(
        [str(_bundled("FastK")), "-k1", f"-N{tmp_path / 'ctl'}", str(HAP1)],
        capture_output=True,
        env=env,
    )
    assert marker.exists()
    marker.unlink()

    _with_path_first(monkeypatch, fake)
    with pytest.raises(RuntimeError, match="FastK failed"):
        FastK.build(HAP1, tmp_path / "out", k=1)
    assert not marker.exists()


def test_missing_bundled_binary_raises(tmp_path, monkeypatch):
    monkeypatch.setattr(_fastk, "__file__", str(tmp_path / "pkg" / "_fastk.so"))
    with pytest.raises(FileNotFoundError, match="bundled FastK"):
        FastK.build(HAP1, tmp_path / "out", k=HAP1_K)


def _forbid_fastk(monkeypatch):
    def forbidden(*args, **kwargs):
        raise AssertionError("FastK was run on input that should be rejected")

    monkeypatch.setattr(_fastk.subprocess, "run", forbidden)


@pytest.fixture
def fastk_must_not_run(monkeypatch):
    """Turn a guard regression into a failure rather than a hung FastK run."""
    _forbid_fastk(monkeypatch)


def _names(directory):
    return sorted(p.name for p in directory.iterdir())


def _short_seqs():
    rng = random.Random(11)
    return [random_seq(rng, HAP1_K - 1), random_seq(rng, 5)]


@pytest.mark.parametrize("name", ["empty.fa", "empty.fq.gz", "empty.bam"])
def test_empty_source_raises(tmp_path, fastk_must_not_run, name):
    source = tmp_path / name
    source.touch()
    with pytest.raises(ValueError, match="source file is empty"):
        FastK.build(source, tmp_path / "out", k=HAP1_K)
    assert _names(tmp_path) == [name]


def test_empty_gzip_raises(tmp_path, fastk_must_not_run):
    source = tmp_path / "empty.fa.gz"
    with gzip.open(source, "wb"):
        pass
    with pytest.raises(ValueError, match="no first read of length >= k"):
        FastK.build(source, tmp_path / "out", k=HAP1_K)
    assert _names(tmp_path) == ["empty.fa.gz"]


def test_header_only_fasta_raises(tmp_path, fastk_must_not_run):
    source = tmp_path / "headers.fa"
    source.write_text(">read0\n>read1\n")
    with pytest.raises(ValueError, match="no first read of length >= k"):
        FastK.build(source, tmp_path / "out", k=HAP1_K)
    assert _names(tmp_path) == ["headers.fa"]


SHORT_WRITERS = {
    "fa": lambda path, seqs: write_fasta(path, seqs),
    "fa.gz": lambda path, seqs: write_fasta(path, seqs, gz=True),
    "fq": lambda path, seqs: write_fastq(path, seqs),
    "fq.gz": lambda path, seqs: write_fastq(path, seqs, gz=True),
}


@pytest.mark.parametrize("ext, write", SHORT_WRITERS.items(), ids=list(SHORT_WRITERS))
def test_only_short_reads_raises(tmp_path, fastk_must_not_run, ext, write):
    source = write(tmp_path / f"short.{ext}", _short_seqs())
    with pytest.raises(ValueError, match="no first read of length >= k"):
        FastK.build(source, tmp_path / "out", k=HAP1_K)
    assert _names(tmp_path) == [source.name]


def test_short_source_in_list_raises(tmp_path, fastk_must_not_run):
    short = write_fasta(tmp_path / "short.fa", _short_seqs())
    with pytest.raises(ValueError, match="short.fa"):
        FastK.build([HAP1, short], tmp_path / "out", k=HAP1_K)
    assert _names(tmp_path) == ["short.fa"]


def test_empty_source_in_list_raises(tmp_path, fastk_must_not_run):
    empty = tmp_path / "empty.fa"
    empty.touch()
    with pytest.raises(ValueError, match="empty.fa"):
        FastK.build([HAP1, empty], tmp_path / "out", k=HAP1_K)
    assert _names(tmp_path) == ["empty.fa"]


@pytest.mark.parametrize("ext, write", SHORT_WRITERS.items(), ids=list(SHORT_WRITERS))
def test_short_first_read_raises_even_if_later_read_is_long(
    tmp_path, fastk_must_not_run, ext, write
):
    rng = random.Random(15)
    source = write(
        tmp_path / f"first_short.{ext}",
        [random_seq(rng, 5), random_seq(rng, 300)],
    )
    with pytest.raises(ValueError, match="no first read of length >= k"):
        FastK.build(source, tmp_path / "out", k=HAP1_K)
    assert _names(tmp_path) == [source.name]


@pytest.mark.parametrize("ext, write", SHORT_WRITERS.items(), ids=list(SHORT_WRITERS))
def test_long_first_read_then_short_reads_builds(tmp_path, ext, write):
    rng = random.Random(12)
    long_seq = random_seq(rng, 300)
    source = write(tmp_path / f"first_long.{ext}", [long_seq, random_seq(rng, 5)])
    db = FastK.build(source, tmp_path / "out", k=HAP1_K, table=True)
    assert dict(db.items()) == canonical_counts([long_seq], HAP1_K)


@pytest.mark.parametrize("chunk", [1, 2, 3, 7])
@pytest.mark.parametrize("ext, write", SHORT_WRITERS.items(), ids=list(SHORT_WRITERS))
def test_guard_reads_across_chunk_boundaries(tmp_path, monkeypatch, ext, write, chunk):
    monkeypatch.setattr(_fastk, "_READ_CHUNK", chunk)
    rng = random.Random(16)
    seq = random_seq(rng, 10)
    exact = write(tmp_path / f"exact.{ext}", [seq, random_seq(rng, 3)])
    _fastk._check_source(str(exact), 10)
    short = write(tmp_path / f"short.{ext}", [seq[:9], random_seq(rng, 300)])
    with pytest.raises(ValueError, match="no first read of length >= k"):
        _fastk._check_source(str(short), 10)


def test_multiline_read_counts_towards_k(tmp_path):
    seq = "acgtacgtacgtacgtacgtacgt"
    source = tmp_path / "lines.fa"
    source.write_text(">read0\nacgtacgt\nacgtacgt\nacgtacgt\n")
    db = FastK.build(source, tmp_path / "out", k=20, table=True)
    assert dict(db.items()) == canonical_counts([seq], 20)


def test_long_fastq_builds(tmp_path):
    rng = random.Random(13)
    seq = random_seq(rng, 300)
    source = write_fastq(tmp_path / "reads.fq", [seq])
    db = FastK.build(source, tmp_path / "out", k=SYNTH_K, table=True)
    assert dict(db.items()) == canonical_counts([seq], SYNTH_K)


def test_read_of_exactly_k_builds(tmp_path):
    rng = random.Random(14)
    seq = random_seq(rng, HAP1_K)
    source = write_fasta(tmp_path / "exact.fa", [seq])
    db = FastK.build(source, tmp_path / "out", k=HAP1_K, table=True)
    assert dict(db.items()) == canonical_counts([seq], HAP1_K)


@pytest.mark.parametrize("profile", [False, True])
def test_ktab_counts_reads_against_existing_table(tmp_path, synth, profile):
    read = random_seq(random.Random(21), 200)
    source = write_fasta(tmp_path / "read.fa", [read])
    counts = canonical_counts(synth.seqs, SYNTH_K)

    db = FastK.build(
        source, tmp_path / "prof", k=SYNTH_K, profile=profile, ktab=synth.db
    )

    expected = [counts.get(canonical(kmer), 0) for kmer in kmers_of(read, SYNTH_K)]
    assert list(db.profiles()) == [(0, expected)]


def test_ktab_on_its_own_reads_matches_profile_flag(tmp_path, synth):
    db = FastK.build(synth.fasta, tmp_path / "prof", k=SYNTH_K, ktab=synth.db)
    assert list(db.profiles()) == list(synth.db.profiles())


def test_ktab_k_defaults_to_table_k(tmp_path, synth):
    db = FastK.build(synth.fasta, tmp_path / "prof", ktab=synth.db)
    assert db.kmer_size == SYNTH_K
    assert list(db.profiles()) == list(synth.db.profiles())


def test_ktab_writes_no_table(tmp_path, synth):
    db = FastK.build(synth.fasta, tmp_path / "prof", k=SYNTH_K, ktab=synth.db)
    with pytest.raises(FileNotFoundError):
        db.items()
    assert not any(".ktab" in name for name in _names(tmp_path))


def test_ktab_with_table_raises(tmp_path, synth, fastk_must_not_run):
    with pytest.raises(ValueError, match="table cannot be set"):
        FastK.build(synth.fasta, tmp_path / "out", k=SYNTH_K, table=True, ktab=synth.db)


def test_ktab_k_mismatch_raises(tmp_path, synth, monkeypatch):
    _forbid_fastk(monkeypatch)
    with pytest.raises(ValueError, match="k-mer size"):
        FastK.build(synth.fasta, tmp_path / "out", k=HAP1_K, ktab=synth.db)


def test_ktab_histogram_only_raises(tmp_path, synth, monkeypatch):
    hist = FastK.build(synth.fasta, tmp_path / "hist", k=SYNTH_K)
    _forbid_fastk(monkeypatch)
    with pytest.raises(FileNotFoundError, match="missing FASTK file"):
        FastK.build(synth.fasta, tmp_path / "out", k=SYNTH_K, ktab=hist)


def test_ktab_missing_part_raises(tmp_path, synth, monkeypatch):
    db = FastK.build(synth.fasta, tmp_path / "tab", k=SYNTH_K, table=True)
    parts = sorted(p for p in tmp_path.iterdir() if p.name.startswith(".tab.ktab."))
    assert parts
    parts[0].unlink()

    _forbid_fastk(monkeypatch)
    with pytest.raises(FileNotFoundError, match="missing FASTK file"):
        FastK.build(synth.fasta, tmp_path / "out", k=SYNTH_K, ktab=db)


def test_ktab_must_be_fastk_instance(tmp_path, fastk_must_not_run):
    with pytest.raises(TypeError, match="ktab must be a FastK instance"):
        FastK.build(HAP1, tmp_path / "out", k=HAP1_K, ktab=str(HAP1))


def test_require_ktab_reflects_table_files(tmp_path, synth):
    with pytest.raises(FileNotFoundError):
        FastK(tmp_path / "none")._require_ktab()
    db = FastK.build(synth.fasta, tmp_path / "tab", k=SYNTH_K, table=True)
    db._require_ktab()


@pytest.mark.parametrize("out_name", ["tab", "tab.hist", "tab.ktab", "tab.prof"])
def test_ktab_out_collision_raises(tmp_path, synth, monkeypatch, out_name):
    tab = FastK.build(synth.fasta, tmp_path / "tab", k=SYNTH_K, table=True)
    _forbid_fastk(monkeypatch)
    with pytest.raises(ValueError, match="out must differ from ktab"):
        FastK.build(synth.fasta, tmp_path / out_name, k=SYNTH_K, ktab=tab)
    assert dict(tab.items()) == canonical_counts(synth.seqs, SYNTH_K)
