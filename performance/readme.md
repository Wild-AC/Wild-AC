# General

An implementation of the Wild-AC algorithm with a focus on maximum performance.


The implementation supports ambiguous amino acids (AAA) as well as mismatches (MM).

# Building from Source

You need CMake and a working C++ compiler to build the Wild-AC executable.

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

The above snipptes will create the WildAC executable and its `WildAC-with-mapping` variant (see below), as well as a test suite `AhoCorasickAmbiguous_test[.exe]`.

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

E.g. the same search as above, writing the report to `hits.csv`:
```
  WildAC-with-mapping protein.fasta peptides.fasta 16 4 0 hits.csv
```

The resulting CSV contains one row per hit, i.e. a peptide occurring twice in a protein yields two rows:

```csv
peptide,protein,index
PEPTIDEK,sp|P12345|SOME_HUMAN,17
PEPTIDEK,sp|P12345|SOME_HUMAN,204
ELVISK,sp|Q99999|OTHER_HUMAN,3
```

  - `peptide`: the peptide (needle) sequence as read from the peptide FASTA
  - `protein`: the identifier of the matched protein, i.e. the first word of its FASTA header
  - `index`: 0-based start position of the peptide within the **full** protein sequence

Rows are grouped by protein in the order the proteins appear in the FASTA, so the output is reproducible
regardless of the number of threads used. Note that all hits are held in memory until the search finishes,
so this variant needs considerably more memory than `WildAC` and is not meant for benchmarking.
