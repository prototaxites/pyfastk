# pyfastk

A set of Python bindings for [FastK](https://github.com/thegenemyers/FASTK).

## Installation

pyfastk is available on pip:

```
pip install pyfastk
```

## Usage

Initialise a FastK object:

```python
from pyfastk import FastK

## Load an existing FastK table
fk_obj = FastK("/path/to/FastK/base") ## or base.hist, base.ktab, base.prof - all are interchangeable

## or build a new table from a fasta file, with k-mer size 21 and homopolymer compression enabled
fk_obj = FastK.build("/path/to/input.fasta", "/path/to/output/base", k=21, compress=True, threads=8, table=True, profile=True)

## Reuse the k-mers of another table to build profiles only (the k-mer table is not rebuilt, so items() and get() are unavailable on the result)
ref_obj = FastK("/path/to/reads_fastk")
prof_obj = FastK.build("/path/to/input.fasta", "/path/to/output/base", threads=8, ktab=ref_obj)

fk_obj.kmer_size ## returns the k-mer size of the table
fk_obj.basename ## returns the database name without its directory or .hist, .ktab or .prof suffix
len(fk_obj) ## returns the number of unique k-mers in the table
fk_obj.items() ## streaming view of (kmer: str, count: int) pairs in alphabetical k-mer order; kmers are lowercase
fk_obj.keys() ## streaming view of the k-mers, in the same order
fk_obj.values() ## streaming view of the counts, in the same order
"aaaaaaaaaaaaaaaaaaaaa" in fk_obj ## True if the k-mer is in the table, in either orientation; False for an invalid k-mer
fk_obj.get("aaaaaaaaaaaaaaaaaaaaa", default=None) ## the count of a specific k-mer, or default if absent; raises ValueError or TypeError for an invalid k-mer
fk_obj["aaaaaaaaaaaaaaaaaaaaa"] ## the count of a specific k-mer; raises KeyError if absent or invalid
fk_obj.profiles() ## iterator over the table's profiles, if they exist, returning (read_number: int, list[int]); read_number is 0-based
fk_obj.histogram(low=None, high=None, instances=False, genescope=False) ## returns the Kmer count histogram as a dict {coverage: count}
fk_obj.delete(hist=True, ktab=True, profile=True) ## delete the hist, ktab and/or prof files, including their parts, from disk
```

Combine tables with Logex. Each call writes one output table, using the FastK Logex expression language. Tables are referred to by letter in the order given: `a` is the first table, `b` the second, and so on, up to 7 tables:

```python
from pyfastk import FastK, Logex

tbl1 = FastK("/path/to/table1")
tbl2 = FastK("/path/to/table2")
## Writes the output table (and histogram, per hist) and returns it as a FastK
## hist options: none, only_histogram, histogram_and_table (default histogram_and_table)
logex_out = Logex("out", "A |+ B", tbl1, tbl2, hist="histogram_and_table")
```

## Licence and third-party code

pyfastk is made available under the MIT licence. See [LICENSE](LICENSE) for details.

Built wheels include the FastK binaries (`FastK`, `Fastrm` and `Logex`), which are built from the FASTK source code. FASTK is Copyright (c) 2020 Dr. Eugene W. Myers and is distributed under the BSD 3-Clause licence. The full text is in [FASTK/LICENSE](FASTK/LICENSE).
