# cython: language_level=3
"""Python access to FASTK histogram, k-mer table and profile files."""

import gzip
import itertools
import os
import struct
import subprocess
import warnings

from cpython.bytes cimport PyBytes_FromStringAndSize
from libc.stdlib cimport free, malloc, realloc

cdef extern from "gene_core.h":
    ctypedef signed long long int64
    ctypedef unsigned char uint8
    ctypedef unsigned short uint16
    char *Prog_Name

cdef extern from "libfastk.h":
    ctypedef struct Histogram:
        int kmer
        int unique
        int low
        int high
        int64 *hist

    ctypedef struct Kmer_Stream:
        int kmer
        int64 nels
        uint8 *csuf

    ctypedef struct Profile_Index:
        int kmer
        int nparts
        int nreads

    Histogram *Load_Histogram(char *name)
    void Modify_Histogram(Histogram *H, int low, int high, int unique)
    void Free_Histogram(Histogram *H)

    Kmer_Stream *Open_Kmer_Stream(char *name)
    void Free_Kmer_Stream(Kmer_Stream *S)
    void First_Kmer_Entry(Kmer_Stream *S)
    void Next_Kmer_Entry(Kmer_Stream *S)
    char *Current_Kmer(Kmer_Stream *S, char *seq)
    int Current_Count(Kmer_Stream *S)

    Profile_Index *Open_Profiles(char *name)
    void Free_Profiles(Profile_Index *P)
    int64 Fetch_Profile(Profile_Index *P, int64 id, int64 plen, uint16 *profile)

cdef char *_PROG_NAME = b"pyfastk"
Prog_Name = _PROG_NAME

_SUFFIXES = (".hist", ".ktab", ".prof")
_FASTA_EXTS = (".fa", ".fasta", ".fna", ".ffn", ".faa")
_FASTQ_EXTS = (".fq", ".fastq")


def _read_stub_header(stub_path):
    with open(stub_path, "rb") as f:
        data = f.read(8)
    if len(data) < 8:
        raise ValueError(f"truncated FASTK file: {stub_path}")
    kmer, nparts = struct.unpack("=ii", data)
    return kmer, nparts


def _read_kmer(path):
    with open(path, "rb") as f:
        data = f.read(4)
    if len(data) < 4:
        raise ValueError(f"truncated FASTK file: {path}")
    return struct.unpack("=i", data)[0]


def _find_fastk():
    binary = os.path.join(os.path.dirname(os.path.abspath(__file__)), "bin", "FastK")
    if not os.access(binary, os.X_OK):
        raise FileNotFoundError(f"bundled FastK binary not found: {binary}")
    return binary


def _fasta_first_read_at_least(lines, k):
    next(lines, None)
    length = 0
    for line in lines:
        if line.startswith(b">"):
            return False
        length += len(line.strip())
        if length >= k:
            return True
    return False


def _check_source(path, k):
    """Raise ValueError for inputs that make FastK run forever.

    FastK hangs on empty files and on FASTA/FASTQ files with no usable read.
    For FASTA/FASTQ only the first record is examined, so the cost does not
    grow with file size. Other formats are not inspected and are left to FastK.
    """
    if os.path.getsize(path) == 0:
        raise ValueError(f"source file is empty: {path}")
    compressed = path.endswith(".gz")
    stem = path[:-3] if compressed else path
    if os.path.splitext(stem)[1].lower() not in _FASTA_EXTS + _FASTQ_EXTS:
        return
    opener = gzip.open if compressed else open
    with opener(path, "rb") as f:
        marker = f.read(1)
        f.seek(0)
        if marker == b"@":
            usable = len(next(itertools.islice(f, 1, 2), b"").strip()) >= k
        elif marker in (b">", b""):
            usable = _fasta_first_read_at_least(iter(f), k)
        else:
            return
    if not usable:
        raise ValueError(f"source has no first read of length >= k={k}: {path}")


class FastK:
    """Access the FASTK histogram, k-mer table and profile files of one dataset.

    ``path`` is the FASTK basename, e.g. ``dir/root`` for ``dir/root.hist``,
    ``dir/root.ktab`` and ``dir/root.prof``. A trailing ``.hist``, ``.ktab``
    or ``.prof`` is accepted and removed. Files are only checked when the
    method that needs them is called.
    """

    def __init__(self, path):
        path = os.fsdecode(path)
        base, ext = os.path.splitext(path)
        if ext in _SUFFIXES:
            path = base
        self._path = path
        self._dir, self._root = os.path.split(path)

    @property
    def kmer_size(self):
        """The k-mer length k, read from the first of the .hist, .ktab or .prof files present."""
        for suffix in _SUFFIXES:
            if os.path.exists(self._path + suffix):
                return _read_kmer(self._path + suffix)
        raise FileNotFoundError(f"no FASTK file found for {self._path} (.hist, .ktab or .prof)")

    @classmethod
    def build(cls, sources, out, *, k=40, table=False, profile=False,
              threads=4, memory=12, tmpdir=None, compress=False):
        """Run FastK on ``sources`` to build a k-mer database and return it.

        ``sources`` is a path (str or os.PathLike) or an iterable of paths to
        FASTA or FASTQ files (optionally gzipped), BAM, SAM or CRAM files, or
        Dazzler DB files (.db or .dam). ``out`` is the output basename, passed
        to FastK as -N, and a trailing .hist, .ktab or .prof is removed as in
        the constructor. Existing FASTK output with the same basename may be
        overwritten.

        k -- k-mer length (-k).
        table -- also write the k-mer table, needed by iter_kmers (-t).
        profile -- also write the read profiles, needed by iter_profile (-p).
        threads -- number of threads (-T).
        memory -- GB of memory for the sorts (-M).
        tmpdir -- directory for temporary files (-P). Defaults to $TMPDIR.
        compress -- homopolymer-compress the input (-c).

        The bundled FastK binary is always used; FASTK binaries on PATH are
        ignored. The bundled directory is also put first on PATH for the FastK
        process only, so its error cleanup (Fastrm) uses the bundled copy.
        Raises FileNotFoundError if the bundled binary or a source is missing,
        ValueError if a source is empty or, for FASTA/FASTQ, its first read is
        shorter than k bases (FastK would never finish on a file with no usable
        read, so it is not run),
        and RuntimeError if FastK fails.
        """
        if isinstance(sources, (str, bytes, os.PathLike)):
            sources = [sources]
        sources = [os.fsdecode(source) for source in sources]
        if not sources:
            raise ValueError("at least one source file is required")
        for source in sources:
            if not os.path.exists(source):
                raise FileNotFoundError(f"source file not found: {source}")
        for source in sources:
            _check_source(source, k)
        fastk = _find_fastk()
        db = cls(out)

        args = [fastk, f"-k{k}", f"-T{threads}", f"-M{memory}", f"-N{db._path}"]
        if table:
            args.append("-t")
        if profile:
            args.append("-p")
        if compress:
            args.append("-c")
        if tmpdir is not None:
            args.append(f"-P{os.fsdecode(tmpdir)}")
        args.extend(sources)

        env = dict(os.environ)
        env["PATH"] = os.path.dirname(fastk) + os.pathsep + env.get("PATH", "")
        result = subprocess.run(args, capture_output=True, text=True, env=env)
        if result.returncode != 0:
            raise RuntimeError(
                f"FastK failed with exit status {result.returncode}:\n{result.stderr.strip()}")
        return db

    def _require(self, paths):
        missing = [p for p in paths if not os.path.exists(p)]
        if missing:
            raise FileNotFoundError(f"missing FASTK file(s): {', '.join(missing)}")

    def _part_path(self, kind, part):
        return os.path.join(self._dir, f".{self._root}.{kind}.{part}")

    def _check_parts(self, stub_suffix, kinds):
        stub = self._path + stub_suffix
        self._require([stub])
        _, nparts = _read_stub_header(stub)
        self._require([self._part_path(kind, part)
                       for kind in kinds
                       for part in range(1, nparts + 1)])

    def get_histogram(self, low=None, high=None, instances=False, genescope=False):
        """Return the k-mer histogram as a dict mapping coverage to count.

        Only coverages with a non-zero count are included. The arguments
        mirror the FASTK Histex options:

        low, high -- restrict the output to coverages in [low, high], as with
            -h[low:]high. Defaults to the full range stored in the histogram.
            The range must lie within the stored range.
        instances -- count k-mers instances instead of unique kmers.
        genescope -- mirror Histex -G for GeneScope.FK: unique counts over a
            range forced to a superset of [1, 1000]. The entry at the high end
            is replaced by the instance total above it divided by the high
            bound, as Histex does. Cannot be combined with instances.

        As in FASTK, the entries at the low and high ends of the range may be
        cumulative counts rather than exact counts for that coverage.
        """
        cdef Histogram *H
        cdef int i
        cdef int lo
        cdef int hi
        cdef dict result
        if genescope and instances:
            raise ValueError("genescope requires unique counts, so instances must be False")
        if genescope:
            if low is None:
                low = 1
            elif low > 1:
                warnings.warn(f"genescope forces low to 1 (got {low})")
                low = 1
            if high is None:
                high = 1000
            elif high < 1000:
                warnings.warn(f"genescope forces high to at least 1000 (got {high})")
                high = 1000

        self._require([self._path + ".hist"])
        name = os.fsencode(self._path)
        H = Load_Histogram(name)
        if H == NULL:
            raise OSError(f"could not read histogram {self._path}.hist")
        result = {}
        try:
            lo = H.low
            hi = H.high
            if low is not None:
                lo = low
            if high is not None:
                hi = high
            if lo < H.low or hi > H.high or lo > hi:
                raise ValueError(
                    f"range [{lo}, {hi}] must lie within the stored histogram "
                    f"range [{H.low}, {H.high}] and have low <= high")
            Modify_Histogram(H, lo, hi, 1 if not instances else 0)
            if genescope:
                H.hist[hi] = H.hist[hi + 2] // hi
            for i in range(lo, hi + 1):
                if H.hist[i] != 0:
                    result[i] = H.hist[i]
        finally:
            Free_Histogram(H)
        return result

    def iter_kmers(self):
        """Iterate over the k-mers in the table.

        Yields ``(kmer, count)`` tuples in sorted k-mer order, where ``kmer``
        is a lowercase ``str`` of length k and ``count`` is an ``int``.
        Files are checked when this method is called; the table itself is
        read lazily as the iterator is consumed.
        """
        self._check_parts(".ktab", ("ktab",))
        return self._iter_kmers()

    def _iter_kmers(self):
        cdef Kmer_Stream *S
        cdef char *seq
        cdef int k

        name = os.fsencode(self._path)
        S = Open_Kmer_Stream(name)
        if S == NULL:
            raise OSError(f"could not open k-mer table {self._path}.ktab")
        k = S.kmer
        seq = <char *>malloc(k + 3)
        if seq == NULL:
            Free_Kmer_Stream(S)
            raise MemoryError()
        try:
            First_Kmer_Entry(S)
            while S.csuf != NULL:
                Current_Kmer(S, seq)
                yield PyBytes_FromStringAndSize(seq, k).decode("ascii"), Current_Count(S)
                Next_Kmer_Entry(S)
        finally:
            free(seq)
            Free_Kmer_Stream(S)

    def iter_profile(self):
        """Iterate over the read profiles.

        Yields ``(read_number, counts)`` tuples, where ``read_number`` is a
        0-based ``int`` and ``counts`` is a ``list`` of ints, one per k-mer
        position in the read. Files are checked when this method is called;
        profiles are decoded lazily as the iterator is consumed.
        """
        self._check_parts(".prof", ("pidx", "prof"))
        return self._iter_profile()

    def _iter_profile(self):
        cdef Profile_Index *P
        cdef int64 cap = 256
        cdef int64 read_id
        cdef int64 n
        cdef int64 i
        cdef uint16 *buf
        cdef uint16 *tmp
        cdef list profile

        name = os.fsencode(self._path)
        P = Open_Profiles(name)
        if P == NULL:
            raise OSError(f"could not open profiles {self._path}.prof")
        buf = <uint16 *>malloc(cap * sizeof(uint16))
        if buf == NULL:
            Free_Profiles(P)
            raise MemoryError()
        try:
            for read_id in range(P.nreads):
                n = Fetch_Profile(P, read_id, cap, buf)
                if n > cap:
                    tmp = <uint16 *>realloc(buf, n * sizeof(uint16))
                    if tmp == NULL:
                        raise MemoryError()
                    buf = tmp
                    cap = n
                    n = Fetch_Profile(P, read_id, cap, buf)
                profile = []
                for i in range(n):
                    profile.append(buf[i])
                yield read_id, profile
        finally:
            free(buf)
            Free_Profiles(P)
