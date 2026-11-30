"""Shared constants and brute-force reference implementations for the tests."""

import gzip
import itertools
import shutil
from collections import Counter
from pathlib import Path

TESTS_DIR = Path(__file__).resolve().parent
HAP1 = TESTS_DIR / "Hap1.fasta"
HAP1_K = 21
SYNTH_K = 11
REPEAT_K = 21

_COMPLEMENT = str.maketrans("acgt", "tgca")


def revcomp(seq):
    return seq.translate(_COMPLEMENT)[::-1]


def canonical(kmer):
    kmer = kmer.lower()
    return min(kmer, revcomp(kmer))


def kmers_of(seq, k):
    seq = seq.lower()
    return [seq[i : i + k] for i in range(len(seq) - k + 1)]


def canonical_counts(seqs, k):
    counts = Counter()
    for seq in seqs:
        counts.update(canonical(kmer) for kmer in kmers_of(seq, k))
    return dict(counts)


def histogram_of(counts):
    """Unique histogram: coverage -> number of distinct k-mers at that coverage."""
    return dict(Counter(counts.values()))


def instance_histogram_of(counts):
    """Instance histogram: coverage -> total k-mer instances at that coverage."""
    return {c: c * n for c, n in Counter(counts.values()).items()}


def expected_window(hist, low, high):
    """Expected get_histogram(low, high): cumulative sums at the two ends, exact inside."""
    out = {c: hist[c] for c in range(low + 1, high) if hist.get(c)}
    below = sum(v for c, v in hist.items() if c <= low)
    above = sum(v for c, v in hist.items() if c >= high)
    if below:
        out[low] = below
    if above:
        out[high] = above
    return out


def expected_profile(seq, counts, k):
    """Per-position canonical counts for one read."""
    return [counts[canonical(kmer)] for kmer in kmers_of(seq, k)]


def random_seq(rng, n):
    return "".join(rng.choice("acgt") for _ in range(n))


def homopolymer_compress(seq):
    return "".join(base for base, _ in itertools.groupby(seq))


def read_fasta(path):
    """Return the lowercased sequences of a FASTA file, plain or gzipped."""
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    seqs = []
    with opener(path, "rt") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                seqs.append("")
            elif line:
                seqs[-1] += line.lower()
    return seqs


def _write_text(path, text, gz=False):
    path = Path(path)
    if gz:
        with gzip.open(path, "wt") as f:
            f.write(text)
    else:
        path.write_text(text)
    return path


def write_fasta(path, seqs, gz=False):
    lines = []
    for i, seq in enumerate(seqs):
        lines.append(f">read{i}")
        lines.extend(seq[j : j + 60] for j in range(0, len(seq), 60))
    return _write_text(path, "\n".join(lines) + "\n", gz)


def write_fastq(path, seqs, gz=False):
    text = "".join(f"@read{i}\n{s}\n+\n{'I' * len(s)}\n" for i, s in enumerate(seqs))
    return _write_text(path, text, gz)


def db_files(base):
    """All files belonging to the FASTK database with basename ``base``."""
    base = Path(base)
    return [
        p
        for p in base.parent.iterdir()
        if p.is_file()
        and (
            p.name.startswith(base.name + ".")
            or p.name.startswith("." + base.name + ".")
        )
    ]


def clone_db(src_base, dst_dir, drop=()):
    """Copy a FASTK database into ``dst_dir`` under the same basename.

    Files whose names contain any string in ``drop`` are left out, so
    ``drop=(".ktab",)`` gives a histogram-only copy.
    """
    src_base = Path(src_base)
    dst_dir = Path(dst_dir)
    dst_dir.mkdir(parents=True, exist_ok=True)
    for f in db_files(src_base):
        if not any(s in f.name for s in drop):
            shutil.copy(f, dst_dir / f.name)
    return dst_dir / src_base.name


def make_script(path, body):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("#!/bin/sh\n" + body + "\n")
    path.chmod(0o755)
    return path
