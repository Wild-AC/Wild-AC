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

The above will build the WildAC executable, as well as a test suite `AhoCorasickAmbiguous_test.exe`.

# Usage

The test can be run using
```
  cd build
  ctest -C Debug
```

The actual `WildAC` program is somewhere in the `./build/` subdirectory, depending on your operating system and CMake configuration.

```
  WildAC <aaa_max> <PROTEIN_SEQ> <PEP_SEQ_1> [<PEP_SEQ_2> ... <PEP_SEQ_N>]
```

For example, for search with up to 4 AAA's in the text *ABZNQ* and the patterns *NQ, ENQ, ADQ, ANQ* run:
```
  WildAC 4 ABZNQ NQ ENQ ADQ ANQ
```

This will output:
```
Loaded protein ABZNQ and 4 peptides

Build trie with 11 nodes and 4 needles.
Trie has 11 nodes
Primary following edge A from node 0 to node 6
Created scout following edge D from node 6 to node 7
Created scout following edge N from node 6 to node 9
Primary following edge B from node 6 to node 0
Sub-Scout created at node 7, exploring edge E ...
Scout died following edge E from node 7 to node 3
 --> died
Sub-Scout created at node 7, exploring edge Q ...
Hit found (Scout): ADQ at pos 0
 --> reached to node 8
Scout died following edge Z from node 7 to node 0
Sub-Scout created at node 9, exploring edge E ...
Scout died following edge E from node 9 to node 3
 --> died
Sub-Scout created at node 9, exploring edge Q ...
Hit found (Scout): ANQ at pos 0
Hit found (Scout): NQ at pos 1
 --> reached to node 10
Scout died following edge Z from node 9 to node 0
Scout died following edge N from node 8 to node 1
Scout died following edge N from node 10 to node 1
Created scout following edge E from node 0 to node 3
No scout created following edge Q from node 0 (ended in root)
Primary following edge Z from node 0 to node 0
Hit found (Scout): ENQ at pos 2
Primary following edge N from node 0 to node 1
Primary following edge Q from node 1 to node 2
Hit found (primary): NQ at pos 3
Found 5 peptides in protein ABZNQ.
```
