# cython: language_level=3
"""Python access to FASTK histogram, k-mer table and profile files."""

import gzip
import os
import struct
import subprocess
import warnings
from collections.abc import ItemsView, KeysView, ValuesView

from cpython.bytes cimport PyBytes_FromStringAndSize
from libc.stdlib cimport calloc, free, malloc, realloc
from libc.string cimport memcpy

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
    int GoTo_Kmer_String(Kmer_Stream *S, char *seq)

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


def _find_bundled(name):
    binary = os.path.join(os.path.dirname(os.path.abspath(__file__)), "bin", name)
    if not os.access(binary, os.X_OK):
        raise FileNotFoundError(f"bundled {name} binary not found: {binary}")
    return binary


_READ_CHUNK = 1 << 16
_WHITESPACE = b" \t\r\n"


def _pieces(f):
    """Yield the file in pieces of at most _READ_CHUNK bytes.

    Each piece is paired with whether it starts a line, so a long line is
    never held in memory whole.
    """
    line_start = True
    while True:
        piece = f.readline(_READ_CHUNK)
        if not piece:
            return
        yield piece, line_start
        line_start = piece.endswith(b"\n")


def _fasta_first_read_at_least(f, k):
    headers = 0
    in_header = False
    bases = 0
    for piece, line_start in _pieces(f):
        if line_start:
            in_header = piece.startswith(b">")
            if in_header:
                headers += 1
                if headers > 1:
                    return False
        if not in_header:
            bases += len(piece.translate(None, _WHITESPACE))
            if bases >= k:
                return True
    return False


def _fastq_first_read_at_least(f, k):
    lines = 0
    bases = 0
    for piece, line_start in _pieces(f):
        if line_start:
            lines += 1
            if lines > 2:
                return False
        if lines == 2:
            bases += len(piece.translate(None, _WHITESPACE))
            if bases >= k:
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
            usable = _fastq_first_read_at_least(f, k)
        elif marker in (b">", b""):
            usable = _fasta_first_read_at_least(f, k)
        else:
            return
    if not usable:
        raise ValueError(f"source has no first read of length >= k={k}: {path}")


_KMER_BASES = frozenset("acgt")


def _encode_kmer(kmer, k):
    if not isinstance(kmer, str):
        raise TypeError(f"k-mer must be a str, not {type(kmer).__name__}")
    if len(kmer) != k:
        raise ValueError(f"k-mer {kmer!r} has length {len(kmer)}, but k={k}")
    encoded = kmer.lower()
    if not _KMER_BASES.issuperset(encoded):
        raise ValueError(f"k-mer {kmer!r} must contain only A, C, G and T")
    return encoded.encode("ascii")


def _encode_or_none(kmer, k):
    try:
        return _encode_kmer(kmer, k)
    except (TypeError, ValueError):
        return None


cdef Kmer_Stream *_open_table(path) except NULL:
    cdef Kmer_Stream *S = Open_Kmer_Stream(os.fsencode(path))
    if S == NULL:
        raise OSError(f"could not open k-mer table {path}.ktab")
    return S


cdef char *_alloc_seq(int k) except NULL:
    # GoTo_Kmer_String reads the byte after the k-mer, so allocate k+3 bytes.
    cdef char *seq = <char *>calloc(k + 3, 1)
    if seq == NULL:
        raise MemoryError()
    return seq


cdef class _KmerLookup:
    """A k-mer table stream that is repositioned on each lookup.

    Opening a stream reads the table's whole prefix index, so FastK keeps one
    of these per table rather than reopening the table for every lookup.
    """
    cdef Kmer_Stream *S
    cdef char *seq
    cdef readonly int k
    cdef readonly int64 nels

    def __cinit__(self, path):
        self.S = _open_table(path)
        self.k = self.S.kmer
        self.nels = self.S.nels
        self.seq = _alloc_seq(self.k)

    def __dealloc__(self):
        if self.S != NULL:
            Free_Kmer_Stream(self.S)
        free(self.seq)

    def count(self, bytes kmer):
        """Return the stored count of ``kmer`` in either orientation, or 0 if absent."""
        if len(kmer) != self.k:
            raise ValueError(f"k-mer length {len(kmer)} != k={self.k}")
        memcpy(self.seq, <char *>kmer, self.k)
        if GoTo_Kmer_String(self.S, self.seq):
            return Current_Count(self.S)
        return 0


class _Values(ValuesView):
    """Streaming view of the counts in a k-mer table.

    Iterating reads the table once, via items(), instead of looking up each
    key separately as the stock ValuesView does.
    """

    def __iter__(self):
        return (count for _, count in self._mapping.items())

    def __contains__(self, value):
        return any(count is value or count == value for _, count in self._mapping.items())


class _Items(ItemsView):
    """Streaming view of the (kmer, count) pairs in a k-mer table.

    Each iteration reads the table from the start, via a fresh stream, so
    iterators from the same view do not share state.
    """

    def __iter__(self):
        return self._mapping._items()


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
        self._lookup = None
        self._lookup_stamp = None

    @property
    def kmer_size(self):
        """The k-mer length k, read from the first of the .hist, .ktab or .prof files present."""
        for suffix in _SUFFIXES:
            if os.path.exists(self._path + suffix):
                return _read_stub_header(self._path + suffix)[0]
        raise FileNotFoundError(f"no FASTK file found for {self._path} (.hist, .ktab or .prof)")

    @property
    def basename(self):
        """The database name without its directory or .hist, .ktab or .prof suffix."""
        return self._root

    @classmethod
    def build(cls, sources, out, *, k=None, table=False, profile=False, ktab=None,
              threads=4, memory=12, tmpdir=None, compress=False):
        """Run FastK on ``sources`` to build a k-mer database and return it.

        ``sources`` is a path (str or os.PathLike) or an iterable of paths to
        FASTA or FASTQ files (optionally gzipped), BAM, SAM or CRAM files, or
        Dazzler DB files (.db or .dam). ``out`` is the output basename, passed
        to FastK as -N, and a trailing .hist, .ktab or .prof is removed as in
        the constructor. Existing FASTK output with the same basename may be
        overwritten.

        k -- k-mer length (-k). Defaults to 40, or to ktab's k-mer size when ktab is
            given. If k is also given with ktab, it must equal ktab's k-mer size.
        table -- also write the k-mer table, needed by items(), get() and iteration (-t).
        profile -- also write the read profiles, needed by profiles() (-p).
        ktab -- a FastK instance whose existing k-mer table is used to count the
            reads for the profiles (-p:). The table is not rebuilt, so it cannot
            be combined with table, profile is implied, and k is ktab's k-mer size.
            Reads are counted as the table was built, so use the same compress
            setting. K-mers missing from the table count as zero.
        threads -- number of threads (-T).
        memory -- GB of memory for the sorts (-M).
        tmpdir -- directory for temporary files (-P). Defaults to $TMPDIR.
        compress -- homopolymer-compress the input (-c).

        The bundled FastK binary is always used; FASTK binaries on PATH are
        ignored.

        Raises FileNotFoundError if the bundled binary, a source, or the k-mer
        table of ktab is missing, ValueError if a source is empty or, for
        FASTA/FASTQ, its first read is shorter than k bases (FastK would never
        finish on a file with no usable read, so it is not run), if k is given
        with ktab and differs from ktab's k-mer size, if table is combined with
        ktab, or if out has the same basename as ktab, TypeError if ktab is not
        a FastK instance, and RuntimeError if FastK fails.
        """
        if isinstance(sources, (str, bytes, os.PathLike)):
            sources = [sources]
        sources = [os.fsdecode(source) for source in sources]
        if not sources:
            raise ValueError("at least one source file is required")
        for source in sources:
            if not os.path.exists(source):
                raise FileNotFoundError(f"source file not found: {source}")
        db = cls(out)
        if ktab is not None:
            if not isinstance(ktab, FastK):
                raise TypeError(f"ktab must be a FastK instance, not {type(ktab).__name__}")
            if table:
                raise ValueError("ktab reuses an existing k-mer table, so table cannot be set")
            if os.path.realpath(db._path) == os.path.realpath(ktab._path):
                raise ValueError(f"out must differ from ktab, which would overwrite it: {ktab._path}")
            ktab._require_ktab()
            table_k = _read_stub_header(ktab._path + ".ktab")[0]
            if k is not None and k != table_k:
                raise ValueError(f"k ({k}) differs from ktab's k-mer size ({table_k})")
            k = table_k
        elif k is None:
            k = 40
        for source in sources:
            _check_source(source, k)
        fastk = _find_bundled("FastK")

        args = [fastk, f"-k{k}", f"-T{threads}", f"-M{memory}", f"-N{db._path}"]
        if table:
            args.append("-t")
        if ktab is not None:
            args.append(f"-p:{ktab._path}")
        elif profile:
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

    def delete(self, *, hist=True, ktab=True, profile=True):
        """Remove this dataset's FASTK files from disk.

        hist -- remove the .hist file.
        ktab -- remove the .ktab file and its .ktab.N parts.
        profile -- remove the .prof file and its .pidx.N and .prof.N parts.

        Files that do not exist are skipped, so calling this again is harmless.
        Only files named after this basename are removed.
        """
        paths = []
        if hist:
            paths.append(self._path + ".hist")
        if ktab:
            paths.append(self._path + ".ktab")
        if profile:
            paths.append(self._path + ".prof")
        kinds = (["ktab"] if ktab else []) + (["pidx", "prof"] if profile else [])
        directory = self._dir or os.curdir
        if kinds and os.path.isdir(directory):
            for name in os.listdir(directory):
                for kind in kinds:
                    prefix = f".{self._root}.{kind}."
                    if name.startswith(prefix) and name[len(prefix):].isdecimal():
                        paths.append(os.path.join(directory, name))
        self._lookup = None
        self._lookup_stamp = None
        for path in paths:
            try:
                os.remove(path)
            except FileNotFoundError:
                pass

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

    def _require_ktab(self):
        self._check_parts(".ktab", ("ktab",))

    def histogram(self, low=None, high=None, instances=False, genescope=False):
        """Return the k-mer histogram as a dict mapping coverage to count.

        Only coverages with a non-zero count are included. The arguments
        mirror the FASTK Histex options:

        low, high -- restrict the output to coverages in [low, high], as with
            -h[low:]high. Defaults to the full range stored in the histogram.
            The range must lie within the stored range.
        instances -- count k-mers instances instead of unique kmers.
        genescope -- mirror Histex -G for GeneScope.FK: unique counts over
            [1, 1000], or up to the stored high if that is lower. The entry at the high end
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
            if high is not None and high < 1000:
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
            elif genescope:
                hi = min(1000, H.high)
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

    def items(self):
        """Return a streaming view of the (kmer, count) pairs in the table, as dict.items() does.

        Iterating yields ``(kmer, count)`` tuples in sorted k-mer order, where
        ``kmer`` is a lowercase ``str`` of length k and ``count`` is an ``int``.
        Files are checked when this method is called; the table itself is
        read lazily as the view is iterated.
        """
        self._require_ktab()
        return _Items(self)

    def __iter__(self):
        """Iterate over the k-mers in the table, in sorted order."""
        pairs = self.items()
        return (kmer for kmer, _ in pairs)

    def _stored_count(self, kmer):
        lookup = self._kmer_lookup()
        encoded = _encode_or_none(kmer, lookup.k)
        return 0 if encoded is None else lookup.count(encoded)

    def __contains__(self, kmer):
        """Return True if ``kmer`` is in the k-mer table, in either orientation.

        Returns False for input that is not a valid k-mer, rather than raising.
        """
        return self._stored_count(kmer) > 0

    def __len__(self):
        """Return the number of distinct k-mers.

        Uses the k-mer table if present, otherwise the histogram, whose total
        is the same number for default histogram() arguments.
        """
        try:
            self._check_parts(".ktab", ("ktab",))
        except FileNotFoundError:
            return sum(self.histogram().values())
        return self._kmer_lookup().nels

    def __bool__(self):
        """Always True, so that testing an object does not read the k-mer table."""
        return True

    def keys(self):
        """Return a view of the k-mers in the table, as dict.keys() does."""
        self._require_ktab()
        return KeysView(self)

    def values(self):
        """Return a streaming view of the counts in the table, as dict.values() does."""
        self._require_ktab()
        return _Values(self)

    def _items(self):
        cdef Kmer_Stream *S = _open_table(self._path)
        cdef int k = S.kmer
        cdef char *seq = NULL
        try:
            seq = _alloc_seq(k)
            First_Kmer_Entry(S)
            while S.csuf != NULL:
                Current_Kmer(S, seq)
                yield PyBytes_FromStringAndSize(seq, k).decode("ascii"), Current_Count(S)
                Next_Kmer_Entry(S)
        finally:
            free(seq)
            Free_Kmer_Stream(S)

    def profiles(self):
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

    def get(self, kmer, default=None):
        """Return the count of ``kmer`` in the k-mer table, or ``default`` if absent.

        ``kmer`` is a str of length k made of A, C, G and T in either case. It
        may be given in either orientation, since the table stores canonical
        k-mers.
        Raises FileNotFoundError if the k-mer table is missing, and ValueError
        or TypeError if ``kmer`` is invalid.
        """
        lookup = self._kmer_lookup()
        count = lookup.count(_encode_kmer(kmer, lookup.k))
        if count == 0:
            return default
        return count

    def __getitem__(self, kmer):
        """Return the count of ``kmer``, raising KeyError if it is absent or not a valid k-mer."""
        count = self._stored_count(kmer)
        if count == 0:
            raise KeyError(kmer)
        return count

    def _kmer_lookup(self):
        self._require_ktab()
        stub = os.stat(self._path + ".ktab")
        # A rebuild under the same basename replaces the stub, so reopen the table when it changes.
        stamp = (stub.st_ino, stub.st_size, stub.st_mtime_ns)
        if self._lookup is None or self._lookup_stamp != stamp:
            self._lookup = _KmerLookup(self._path)
            self._lookup_stamp = stamp
        return self._lookup
