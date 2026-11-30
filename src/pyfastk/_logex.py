import os
import subprocess
from enum import StrEnum

from pyfastk._fastk import FastK, _find_bundled, _read_stub_header

MAX_TABLES = 7


class HistogramOutput(StrEnum):
    """What Logex writes besides the k-mer table.

    NONE -- the k-mer table only.
    ONLY_HISTOGRAM -- the histogram only (Logex -H). The result has no k-mer table.
    HISTOGRAM_AND_TABLE -- the histogram and the k-mer table (Logex -h).
    """

    NONE = "none"
    ONLY_HISTOGRAM = "only_histogram"
    HISTOGRAM_AND_TABLE = "histogram_and_table"


_HIST_FLAGS = {
    HistogramOutput.NONE: [],
    HistogramOutput.ONLY_HISTOGRAM: ["-H"],
    HistogramOutput.HISTOGRAM_AND_TABLE: ["-h"],
}


def Logex(
    output, expression, *tables, hist=HistogramOutput.HISTOGRAM_AND_TABLE, threads=4
):
    """Combine k-mer tables with a Logex expression and return the result as a FastK.

    output -- the output table name, as a str, bytes or os.PathLike. It may include
        a directory; without one it is written to the current directory. A trailing
        .hist, .ktab or .prof is removed, as in the FastK constructor.
    expression -- a Logex expression, without '='. It refers to the tables by
        letter in order: a is the first table, b the second, and so on, e.g.
        ``"a |+ b"``.
    tables -- one to seven FastK instances with the same k-mer size.
    hist -- a HistogramOutput, or its value as a str, saying what else to write.
    threads -- number of threads (-T).

    Before Logex runs, any existing ``output.hist``, ``output.ktab`` and their
    parts are deleted, so nothing from an earlier run is left over. An
    ``output.prof`` is kept. If Logex then fails, the deleted files are not
    restored.

    Raises TypeError if output or expression has the wrong type or a table is not
    a FastK, ValueError if output is empty, starts with '-' or contains '=', the
    expression contains '=', hist is malformed, the number of tables is outside 1 to 7, the
    tables differ in k, or the output is also an input table, FileNotFoundError if
    a table or the output directory is missing, and RuntimeError if Logex fails.
    """
    hist = HistogramOutput(hist)
    if not isinstance(output, (str, bytes, os.PathLike)):
        raise TypeError(f"output must be a path, not {type(output).__name__}")
    out = FastK(output)
    if not out._root:
        raise ValueError(f"output name is empty: {output!r}")
    if out._path.startswith("-"):
        raise ValueError(f"output name must not start with '-': {out._path!r}")
    if "=" in out._path:
        raise ValueError(f"output path must not contain '=': {out._path!r}")
    if not isinstance(expression, str):
        raise TypeError(f"expression must be a str, not {type(expression).__name__}")
    if "=" in expression:
        raise ValueError(f"expression must not contain '=': {expression!r}")

    if not 1 <= len(tables) <= MAX_TABLES:
        raise ValueError(f"expected 1 to {MAX_TABLES} tables, got {len(tables)}")
    for table in tables:
        if not isinstance(table, FastK):
            raise TypeError(
                f"tables must be FastK instances, not {type(table).__name__}"
            )
        table._require_ktab()
    ks = {_read_stub_header(table._path + ".ktab")[0] for table in tables}
    if len(ks) > 1:
        raise ValueError(f"tables have different k-mer sizes: {sorted(ks)}")

    out_dir = out._dir or os.curdir
    if not os.path.isdir(out_dir):
        raise FileNotFoundError(f"output directory does not exist: {out_dir}")
    out_real = os.path.realpath(out._path)
    for table in tables:
        if os.path.realpath(table._path) == out_real:
            raise ValueError(
                f"output {out._path} is also an input table and would be overwritten"
            )

    # Removed before Logex runs so that a shorter new table cannot leave stale parts behind.
    out.delete(profile=False)
    args = [
        _find_bundled("Logex"),
        f"-T{threads}",
        *_HIST_FLAGS[hist],
        f"{out._path}={expression}",
        *(os.path.abspath(table._path) for table in tables),
    ]
    # Logex prompts before replacing an existing table. The old table was just removed,
    # so the answer is only a safeguard against the prompt blocking on stdin.
    result = subprocess.run(
        args, input="y\n", capture_output=True, text=True, check=False
    )
    if result.returncode != 0:
        raise RuntimeError(
            f"Logex failed with exit status {result.returncode}:\n{result.stderr.strip()}"
        )
    return out
