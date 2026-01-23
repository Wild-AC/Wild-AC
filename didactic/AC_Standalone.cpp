// AC_Standalone.cpp : This file contains the 'main' function. Program execution begins and ends there.

#include <iostream>
#include <string>
#include <vector>

#include "AhoCorasickAmbiguous.h"

using namespace std;

int main(int argc, char** argv)
{
  if (argc < 4) {
    std::cerr << "Usage: " << argv[0] << " <aaa_max> <PROTEIN_SEQ> <PEP_SEQ_1> [<PEP_SEQ_2> ... <PEP_SEQ_N>]\n"
                 "  e.g. " << argv[0] << " 4 ABZNQ NQ ENQ ADQ ANQ\n";
    return 1;
  }
  int aaa_max = atoi(argv[1]); // maximum number of ambiguous amino acids allowed in a hit

  string protein = argv[2];
  vector<string> peptides(argv + 3, argv + argc);
  std::cout << "Loaded proteins " << protein << " and " << peptides.size() << " peptides\n";

  AC::ACTrie ac_trie(peptides, aaa_max);
  std::cout << "Trie has " << ac_trie.size() << " nodes\n";

  int hit_counter{0};

  AC::ACTrieState ac_state;

  // search all peptides in the protein
  ac_state.setQuery(protein);
  while (ac_trie.nextHits(ac_state))
  {
    hit_counter += ac_state.hits.size();
  };

  std::cout << "Found " << hit_counter << " peptides in protein " << protein << ".\n";
}

