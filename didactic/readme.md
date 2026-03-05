# General

An implementation of the Wild-AC algorithm without optimizing the code and data layout for speed.
This implementation focusses on maximum transparency to foster algorithmic understanding for the reader.

The implementation supports ambiguous amino acids (AAA), but no mismatches for clarity.

# Building from Source

You need CMake and a working C++ compiler to build the Wild-AC executable.

Available build types are `Release` (default) or `Debug`.

Release is the default build:
```bash
cmake -S . -B build 
cmake --build build
```

Configure the build with an explicitly desired build type, e.g.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Debug
cmake --build build
```

# Usage

```
  Wild-AC <aaa_max> <PROTEIN_SEQ> <PEP_SEQ_1> [<PEP_SEQ_2> ... <PEP_SEQ_N>]
```

For example, for search with up to 4 AAA's in the text *ABZNQ* and the patterns *NQ, ENQ, ADQ, ANQ* run:
```
  Wild-AC 4 ABZNQ NQ ENQ ADQ ANQ
```