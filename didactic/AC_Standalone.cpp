// AC_Standalone.cpp : This file contains the 'main' function. Program execution begins and ends there.

#include <chrono>   // for timing
#include <iostream>
#include <fstream> // for ifstream
#include <string>
#include <vector>

#include <omp.h>

#include "AhoCorasickAmbiguous.h"

#ifdef _MSC_VER 
#include "windows.h"
#include "psapi.h"
#elif __APPLE__
#include <mach/mach.h>
#include <mach/mach_init.h>
#elif __linux__
    #include <cstdio>
    #include <unistd.h>
    #include <sys/resource.h> // for rusage
#endif

using namespace std;

// a very naive function to read a FASTA file
vector<string> readFASTA(const string& filename)
{
  vector<string> sequences;
  string line, sequence;
  ifstream file(filename);

  if (!file.is_open()) {
    cerr << "Error opening file: " << filename << endl;
    return sequences;
  }
  while (getline(file, line)) {
    if (line.empty() || line[0] == '>') { // skip header lines
      if (!sequence.empty()) {
        sequences.push_back(sequence);
        sequence.clear();
      }
    }
    else {
      if (*line.rbegin() == '\r') line.pop_back(); // Linux keeps \r at the end of lines for FASTA files with Windows' \n\r; remove it
      sequence += line; // append sequence lines
    }
  }

  if (!sequence.empty()) { // add the last sequence
    sequences.push_back(sequence);
  }
  return sequences;
}

struct PeptideHitsStats
{
  size_t total_peptides = 0; // total number of peptides processed
  void merge(const PeptideHitsStats& other) {
    total_peptides += other.total_peptides;
  }
};


void search(const std::vector<string>& peptides, AC::ACTrie& trie, AC::ACTrieState& state, const string& prot, PeptideHitsStats& func_threads)
{
  state.setQuery(prot);
  while (trie.nextHits(state))
  {
    func_threads.total_peptides += state.hits.size();
  };
  /**
  /for (auto h : state.hits)
  {
    std::cout << "Found needle #" << h.needle_index << "(" << peptides[h.needle_index] << ") at pos " << h.query_pos << " in protein " << prot << "\n";
    // here you could do something with the hit, e.g., store it in a vector or print it
  }
  **/
  func_threads.total_peptides += state.hits.size();
}

int main(int argc, char** argv)
{
  if (argc < 3) {
    std::cerr << "Usage: " << argv[0] << " </path/to/proteinDB.fasta> </path/to/peptides.fasta> [<nr_threads>] [<aaa_max>=0]\n";
    return 1;
  }
  string fasta_proteins = argv[1];
  string fasta_peptides = argv[2];
  int nr_threads = argc >= 4 ? atoi(argv[3]) : 1; // number of threads to use, default is 1
  int aaa_max = argc >= 5 ? atoi(argv[4]) : 0;  // maximum number of ambiguous amino acids allowed in a hit

  auto proteins = readFASTA(fasta_proteins);
  auto peptides = readFASTA(fasta_peptides);
  std::cout << "Loaded " << proteins.size() << " proteins and " << peptides.size() << " peptides\n";

  AC::ACTrie ac_trie(peptides, aaa_max);
  std::cout << "Trie has " << ac_trie.size() << " nodes\n";

  int prot_count = proteins.size();
  PeptideHitsStats stats;
  omp_set_num_threads(nr_threads); // set number of threads for OpenMP
  #pragma omp parallel
  {
    AC::ACTrieState ac_state;
    PeptideHitsStats stats_threads;

    // search all peptides in each protein
    #pragma omp for schedule(dynamic) nowait
    for (int i = 0; i < prot_count; ++i)
    {
      search(peptides, ac_trie, ac_state, proteins[i], stats_threads);
    } // end parallel FOR

    // join results
    #pragma omp critical(joinAC)
    {
      stats.merge(stats_threads);
    } 
  } // end omp parallel


  std::cout << "Found " << stats.total_peptides << " peptides in " << prot_count << " proteins.\n";
  std::cout << "# of hits: " << stats.total_peptides << "\n";
 
}

