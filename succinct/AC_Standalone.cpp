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
vector<std::pair<string, string>> readFASTA(const string& filename)
{
  vector<std::pair<string, string>> sequences;
  string line, sequence, header;
  ifstream file(filename);

  if (!file.is_open()) {
    cerr << "Error opening file: " << filename << endl;
    return sequences;
  }
  while (getline(file, line)) {
    if (line.empty()) continue;
    if (line[0] == '>') { // skip header lines
      if (!sequence.empty()) {
        sequences.push_back({header, sequence});
        sequence.clear();
      }
      header = line.substr(1); // store header without '>'
    }
    else {
      if (*line.rbegin() == '\r') line.pop_back(); // Linux keeps \r at the end of lines for FASTA files with Windows' \n\r; remove it
      sequence += line; // append sequence lines
    }
  }

  if (!sequence.empty()) { // add the last sequence
    sequences.push_back({ header, sequence });
  }
  return sequences;
}

bool getProcessPeakMemoryConsumption(size_t& mem_virtual)
{
  mem_virtual = 0;
#ifdef _MSC_VER
  PROCESS_MEMORY_COUNTERS_EX pmc;
  if (!GetProcessMemoryInfo(GetCurrentProcess(), (PROCESS_MEMORY_COUNTERS*)&pmc, sizeof(pmc)))
  {
    return false;
  }
  mem_virtual = pmc.PeakWorkingSetSize / 1024; // byte to KB
  return true;
#elif __APPLE__
  rusage ru;
  if (getrusage(0, &ru) == 0) // success;
  {
    mem_virtual = ru.ru_maxrss / 1024; // reported in bytes (whereas Linux is KB!). Convert to KB
    return true;
  }
  return false;
#else // Linux
    rusage ru;
    if (getrusage(0, &ru) == 0) // success;
    {
      mem_virtual = ru.ru_maxrss; // in KB already
      return true;
    }
  return false;
#endif
}

struct Timer
{
  Timer() : start_(std::chrono::high_resolution_clock::now()) {}
  void reset() { start_ = std::chrono::high_resolution_clock::now(); }
  double elapsed() const {
    auto end = std::chrono::high_resolution_clock::now();
    return std::chrono::duration<double>(end - start_).count();
  }

private:
  std::chrono::high_resolution_clock::time_point start_;
};

string getMaxMemUsage()
{
  string mem_usage;
  {
    size_t mem_virtual(0);
    getProcessPeakMemoryConsumption(mem_virtual);
    if (mem_virtual != 0) mem_usage = to_string(mem_virtual / 1024) + "";
  }
  return mem_usage;
}

struct PeptideHitsStats
{
  size_t total_peptides = 0; // total number of peptides processed
  void merge(const PeptideHitsStats& other) {
    total_peptides += other.total_peptides;
  }
};


void search(const auto& peptides, OpenMS::ACTrie& trie, OpenMS::ACTrieState& state, const string& prot, const string& protname, PeptideHitsStats& func_threads, std::ostream* print)
{
  state.setQuery(prot);
  while (trie.nextHits(state))
  {
    func_threads.total_peptides += state.hits.size();
    
    if (print)
    {
      for (auto h : state.hits)
      { // here you could do something with the hit, e.g., store it in a vector or print it
        //*print << "Found needle #" << h.needle_index << "(" << peptides[h.needle_index] << ") at pos " << h.query_pos << " in protein " << prot << "\n";
        *print << peptides[h.needle_index].second << '\t' << protname << " at pos " << h.query_pos << '\n';
      }
    }
    
  };

  func_threads.total_peptides += state.hits.size();
}

int main(int argc, char** argv)
{
  if (argc < 3) {
    std::cerr << "Usage: " << argv[0] << " </path/to/proteinDB.fasta> </path/to/peptides.fasta> [<nr_threads>] [<aaa_max>=0] [<mm_max>=0] [outfile results]\n";
    return 1;
  }
  string fasta_proteins = argv[1];
  string fasta_peptides = argv[2];
  int nr_threads = argc >= 4 ? atoi(argv[3]) : 1; // number of threads to use, default is 1
  int aaa_max = argc >= 5 ? atoi(argv[4]) : 0;  // maximum number of ambiguous amino acids allowed in a hit
  int mm_max = argc >= 6 ? atoi(argv[5]) : 0;  // maximum number of mismatches allowed in a hit

  std::ofstream* output = nullptr;
  if (argc == 7)
  {
    output = new std::ofstream(argv[6]);
    if (!output->is_open())
    {
      std::cerr << "Could not open output file " << argv[6] << "\n";
      return 1;
    }
  }

  Timer total_time;

  Timer load_time;
  auto proteins = readFASTA(fasta_proteins);
  auto peptides = readFASTA(fasta_peptides);
  load_time.reset();
  std::cout << "Loaded " << proteins.size() << " proteins and " << peptides.size() << " peptides in " << load_time.elapsed() << " seconds.\n";

  Timer timer;
  OpenMS::ACTrie ac_trie(aaa_max, mm_max);
  bool peptide_has_X{ false }; // if any peptide contains an 'X', we switch off protein-X splitting (see below)

  for (const auto& peptide : peptides) 
  {
    if (peptide.second.find('X') != std::string::npos)
    {
      peptide_has_X = true; // if any peptide has an 'X', we cannot split proteins at 'X'
    }
    ac_trie.addNeedle(peptide.second);
  }
  std::cout << "Ambiguous peptides detected? " << (peptide_has_X ? "YES\n" : "NO\n");
  ac_trie.compressTrie();
  std::cout << "trie has " << ac_trie.size() << " nodes after compression\n";
  auto construct_time = timer.elapsed();
  std::cout << "Constructed ACTrie with " << ac_trie.getNeedleCount() << " needles in " << construct_time << " seconds.\n";

  timer.reset();
  const std::string jumpX(aaa_max + mm_max + 100, 'X'); // jump over stretches of 'X' which cost a lot of time; +1 because AXXA is a valid hit for aaa_max == 2 (cannot split it)

  int prot_count = proteins.size();
  int DB_AA_count = 0;
  PeptideHitsStats stats;
  omp_set_num_threads(nr_threads); // set number of threads for OpenMP
  #pragma omp parallel
  {
    OpenMS::ACTrieState ac_state;
    PeptideHitsStats stats_threads;

    // search all peptides in each protein
    #pragma omp for schedule(dynamic) nowait
    for (int i = 0; i < prot_count; ++i)
    {
      const auto& prot_seq = proteins[i];
      DB_AA_count += prot_seq.second.size();

      // check if there are stretches of 'X' in the protein, but not in the peptide
      //if (0) // !peptide_has_X && prot_seq.find('X') != string::npos)  // skip this for now; complicates comparison
      if (size_t offset; !peptide_has_X && (offset = prot_seq.second.find('X')) != string::npos)
      {
        --offset; // re-find the first 'X'
        //std::cout << jumpX << " in protein " << proteins[i] << "?\n";
          // create chunks of the protein (splitting it at stretches of 'X..X') and feed them to AC one by one
        size_t start = 0;
        while ((offset = prot_seq.second.find(jumpX, offset + 1)) != std::string::npos)
        {
          //std::cout << "found X..X at " << start << "..." << offset << '\n';
          //std::cout << "substr: " << start << "..." << offset + jumpX.size() - start << "\n";
          search(peptides, ac_trie, ac_state, prot_seq.second.substr(start, offset + jumpX.size() - start - 1), prot_seq.first, stats_threads, output);
          // skip ahead while we encounter more X...
          while (offset + jumpX.size() < prot_seq.second.size() && prot_seq.second[offset + jumpX.size()] == 'X') ++offset;
          start = offset + 1;
          //std::cout << "  new start: " << start << "\n";
        }
        // last chunk
        if (start < prot_seq.second.size())
        {
          //std::cout << "found X..X at " << start << "..." << offset << '\n';
          //std::cout << "substr: " << start << "..." << offset + jumpX.size() - start << "\n";
          search(peptides, ac_trie, ac_state, prot_seq.second.substr(start), prot_seq.first, stats_threads, output);
        }
      }
      else // search the whole protein at once
      {
        search(peptides, ac_trie, ac_state, prot_seq.second, prot_seq.first, stats_threads, output);
      }
    } // end parallel FOR

    // join results
    #pragma omp critical(PeptideIndexer_joinAC)
    {
      ac_trie.getAllHits(ac_state); // clear any remaining hits
      stats.merge(stats_threads);
    } 
  } // end omp parallel


  auto search_time = timer.elapsed();
  auto total_time_elapsed = total_time.elapsed();
  std::cout << "Found " << stats.total_peptides << " peptides in " << prot_count << " proteins in " << search_time << " seconds (total time:" << total_time_elapsed << ").\n";
  std::cout << "Average time per hit: " << (search_time / stats.total_peptides) * 1000.0 << " ms\n";
  std::cout << "Average time per traversed Text-AA: " << (search_time / DB_AA_count) * 1e6 << " ns\n";
  std::cout << "# of hits: " << stats.total_peptides << "\n";
  
  // 
  std::cerr << "# max mem; hits; time total; time search; time construct; nr threads; aaa_max; mm_max;fasta_db;fasta_peptides\n";
  std::cerr << getMaxMemUsage() << ";" <<
    stats.total_peptides << ";" <<
    total_time_elapsed << ";" <<
    search_time << ";" <<
    construct_time << ";" <<
    nr_threads << ";" <<
    aaa_max << ";" <<
    mm_max << ";" <<
    fasta_proteins << ";" <<
    fasta_peptides << "\n";
}

