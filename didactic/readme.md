# General

An implementation of the Wild-AC algorithm with a focus on maximum simplicity to foster algorithmic understanding for the reader.


The implementation supports ambiguous amino acids (AAA), but no mismatches for clarity.

# Building from Source

You need CMake and a working C++20 compiler to build the Wild-AC executable.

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

The above snipptes will create the WildAC executable, as well as a test suite `AhoCorasickAmbiguous_test[.exe]`.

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
Primary following edge A from node 0 to node 1
# Created scout following edge D from node 1 to node 2
# Created scout following edge N from node 1 to node 4
Primary following edge B from node 1 to node 0
## Creating sub-scouts from current scout at node 2...
Sub-Scout created at node 2, exploring edge E ...
 --> sub-scout died at node 8 (due to prefix loss of 2)
Sub-Scout created at node 2, exploring edge Q ...
!!! Hit found (Scout): ADQ at text-position 0
 --> sub-scout reached node 3 (will be put in scout queue)
## End sub-scout creation
 --> Scout died following edge Z from node 2 to node 0 (due to prefix loss of 3)
## Creating sub-scouts from current scout at node 4...
Sub-Scout created at node 4, exploring edge E ...
 --> sub-scout died at node 8 (due to prefix loss of 2)
Sub-Scout created at node 4, exploring edge Q ...
!!! Hit found (Scout): ANQ at text-position 0
!!! Hit found (Scout): NQ at text-position 1
 --> sub-scout reached node 5 (will be put in scout queue)
## End sub-scout creation
 --> Scout died following edge Z from node 4 to node 0 (due to prefix loss of 3)
 --> Scout died following edge N from node 3 to node 6 (due to prefix loss of 3)
 --> Scout died following edge N from node 5 to node 6 (due to prefix loss of 3)
# Created scout following edge E from node 0 to node 8
# No scout created following edge Q from node 0 (ended in root)
Primary following edge Z from node 0 to node 0
 --> Scout successfully followed edge N from node 8 to node 9
!!! Hit found (Scout): ENQ at text-position 2
!!! Hit SKIPPED (Scout), since AAA is not included: NQ at text-position 3
 --> Scout successfully followed edge Q from node 9 to node 10
Primary following edge N from node 0 to node 6
Primary following edge Q from node 6 to node 7
!!! Hit found (primary): NQ at text-position 3
Found 5 peptides in protein ABZNQ.
```
