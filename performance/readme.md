# General

An implementation of the Wild-AC algorithm with a focus on maximum performance.


The implementation supports ambiguous amino acids (AAA) as well as mismatches (MM).

# Building from Source

You need CMake and a working C++20 compiler to build the Wild-AC executable.

Available build types are `Release` (default) or `Debug` and  `RelWithDbgOpt` (custom). The latter gives maximum compiler optimization **plus** enhanced debug and profiling support meant for Linux Perf tools.

Release is the default build:
```bash
cmake -S . -B build 
cmake --build build
```

Configure the build with an explicitly desired build type, e.g.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=RelWithDbgOpt
cmake --build build
```

The above snipptes will create the `WildAC` executable and its `WildAC-with-mapping` variant (see below), as well as a test suite `AhoCorasickAmbiguous_test[.exe]`.

# Usage

The test can be run using
```
  cd build
  ctest -C Debug
```

The actual `WildAC` program is somewhere in the `./build/` subdirectory, depending on your operating system and CMake configuration.

```
  WildAC </path/to/proteinDB.fasta> </path/to/peptides.fasta> [<nr_threads>] [<aaa_max>=0] [<mm_max>=0]
```

For example, for search all peptides in `peptides.fasta` against all proteins in `proteins.fasta` with up to 4 AAA's, no mismatches and using 16 threads run:
```
  WildAC protein.fasta peptides.fasta 16 4
```

## Reporting the actual hits

`WildAC` only counts hits (to keep the benchmark free of I/O). If you need to know *which* peptide matched
*where*, use `WildAC-with-mapping`, which takes the same arguments plus an optional output filename:

```
  WildAC-with-mapping </path/to/proteinDB.fasta> </path/to/peptides.fasta> [<nr_threads>] [<aaa_max>=0] [<mm_max>=0] [<mapping.csv>=mapping.csv]
```

E.g. the same search as above, writing the mapping of peptides to proteins to `hits.csv`:
```
  WildAC-with-mapping protein.fasta peptides.fasta 16 4 0 hits.csv
```


The `hits.csv` contains the columns:

  - `peptide`: the peptide (needle) sequence as read from the peptide FASTA
  - `peptide_name`: the identifier of the peptide entry it came from, i.e. the first word of its FASTA header
  - `protein`: the identifier of the matched protein, i.e. the first word of its FASTA header
  - `index`: 0-based start position of the peptide within the **full** protein sequence

Note that the same sequence may occur multiple times in the peptide FASTA (e.g. a tryptic peptide shared by
several paralogs). Each occurrence is a separate needle and therefore produces its own row — identical except
for `peptide_name`, which tells you which entry it came from.

The resulting CSV contains one row per hit (a peptide occurring twice in a protein yields two rows):

```csv
peptide,peptide_name,protein,index
TDETIIVIR,sp|P32768|FLO1_YEAST,sp|P32768|FLO1_YEAST,349
TDETIIVIR,sp|P32768|FLO1_YEAST,sp|P32768|FLO1_YEAST,394
...
TDETIIVIR,sp|P32768|FLO1_YEAST,sp|P39712|FLO9_YEAST,349
TDETIIVIR,sp|P32768|FLO1_YEAST,sp|P39712|FLO9_YEAST,394
...
```

The flocculin `FLO1` is built from tandem repeats of a 45 AA unit and this tryptic peptide starts each of them,
so it matches the very same protein at nine positions (349, 394, ..., 709) — and its paralog `FLO9` carries the
same repeat region, hence the identical offsets there.

Rows are grouped by protein in the order the proteins appear in the FASTA, so the output is reproducible
regardless of the number of threads used. Note that all hits are held in memory until the search finishes,
so this variant needs considerably more memory than `WildAC` and is not meant for benchmarking.
