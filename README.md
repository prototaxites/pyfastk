# pyfastk

A set of Python bindings for [FastK](https://github.com/thegenemyers/FASTK).

## Installation

TBD

## Usage

Initialise a FastK object:

```python
from pyfastk import FastK

## Load an existing FastK table
fk_obj = FastK("/path/to/FastK/base") ## or base.hist, base.ktab, base.prof - all are interchangeable

## or build a new table from a fasta file, with k-mer size 21 and homopolymer compression enabled
fk_obj = FastK.build("/path/to/input.fasta", "/path/to/output/base", k=21, compress=True, threads=8, table=True, profile=True)

## Build profiles from another FastK object
prof_obj = FastK("/path/to/reads_fastk")
fk_obj = FastK.build("/path/to/input.fasta", "/path/to/output/base", threads=8, ktab=prof_obj)

fk_obj.kmer_size ## returns the k-mer size of the table
len(fk_obj) ## returns the number of unique k-mers in the table
fk_obj.items() ## iterator over alphabetically-sorted k-mers and their counts, yielding (kmer: str, count: int)
fk_obj.get("aaaaaaaaaaaaaaaaaaaaa") ## get the count of a specific k-mer
fk_obj.profiles() ## iterator over the table's profiles, if they exist, returning (read_number: int, list[int])
fk_obj.histogram(low=None, high=None, instances=False, genescope=False) ## returns the Kmer count histogram as a dict {coverage: count}
fk_obj.delete(hist=True, ktab=True, profile=True) # delete the table from disk.
```

Compare FastK tables using Logex. You can build one table at a time using the FastK Logex expression language:

```python
from pyfastk import Logex

tbl1 = FastK("/path/to/table1")
tbl2 = FastK("/path/to/table2")
## You can work with up to 7 tables, like FastK's Logex
## hist options: none,only_histogram,histogram_and_table (default histogram_and_table)
logex_out = Logex("out", "A |+ B", tbl1, tbl2, hist="histogram_and_table")
```
