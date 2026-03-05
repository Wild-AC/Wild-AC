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

The above snipptes will create the WildAC executable, as well as a test suite `AhoCorasickAmbiguous_test[.exe]`.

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
