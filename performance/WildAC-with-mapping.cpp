// WildAC-with-mapping.cpp : Same as WildAC.cpp, but additionally writes a 'mapping.csv' report
// which lists every single hit as 'peptide, source peptide name, matched protein, matched index'.
//
// Note: in contrast to WildAC.cpp (which only counts hits), all hits are kept in memory until the
//       search is done, in order to write them out in a deterministic order (i.e. independent of
//       the number of threads used). Expect a considerably higher memory consumption.
//


#include <chrono>   // for timing
#include <cstdint>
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

/// A FASTA file, i.e. an identifier plus a sequence for each entry (both vectors have the same size)
struct FASTAData
{
  vector<string> ids;       ///< identifier of each entry, i.e. the first word of its header line
  vector<string> sequences; ///< sequence of each entry

  size_t size() const { return sequences.size(); }
};

/// extract the identifier from a FASTA header line, i.e. the first word after the '>'
static string parseID(const string& header)
{
  const size_t start = header.find_first_not_of("> \t", 0);
  if (start == string::npos) return "";
  const size_t end = header.find_first_of(" \t", start);
  return header.substr(start, end == string::npos ? string::npos : end - start);
}

// a very naive function to read a FASTA file (keeping the identifiers, in contrast to WildAC.cpp)
// Entries whose header is missing or empty are named '<fallback_id_prefix><running number>'
FASTAData readFASTA(const string& filename, const string& fallback_id_prefix)
{
  FASTAData data;
  string line, sequence, id;
  ifstream file(filename);

  if (!file.is_open()) {
    cerr << "Error opening file: " << filename << endl;
    return data;
  }
  while (getline(file, line)) {
    if (!line.empty() && *line.rbegin() == '\r') line.pop_back(); // Linux keeps \r at the end of lines for FASTA files with Windows' \n\r; remove it
    if (line.empty() || line[0] == '>') { // skip header lines
      if (!sequence.empty()) {
        data.ids.push_back(id.empty() ? fallback_id_prefix + to_string(data.sequences.size()) : id);
        data.sequences.push_back(sequence);
        sequence.clear();
      }
      if (!line.empty()) id = parseID(line); // a new entry starts here (an empty line just terminates the current one)
    }
    else {
      sequence += line; // append sequence lines
    }
  }

  if (!sequence.empty()) { // add the last sequence
    data.ids.push_back(id.empty() ? "protein_" + to_string(data.sequences.size()) : id);
    data.sequences.push_back(sequence);
  }
  return data;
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

/// A single row of the mapping report; the protein is implicitly given by the protein this row is stored for
struct MappingRow
{
  uint32_t peptide_index; ///< index of the peptide (as passed into ACTrie's addNeedle())
  uint32_t position;      ///< 0-based start position of the hit within the (full!) protein sequence
};


/// Search all needles in @p prot (which is the substring of a protein starting at @p query_offset)
/// and append all hits to @p rows (as well as counting them in @p func_threads)
void search(OpenMS::ACTrie& trie, OpenMS::ACTrieState& state, const string& prot, const size_t query_offset,
            vector<MappingRow>& rows, PeptideHitsStats& func_threads)
{
  state.setQuery(prot);
  while (trie.nextHits(state)) // loop until the query is exhausted; hits are cleared on every call, so collect them right away
  {
    for (const auto& h : state.hits)
    {
      rows.push_back({ h.needle_index, uint32_t(h.query_pos + query_offset) });
    }
    func_threads.total_peptides += state.hits.size();
  };
}

/// quote a CSV field if it contains a character which would break the format
static string csvEscape(const string& field)
{
  if (field.find_first_of(",\"\r\n") == string::npos) return field;
  string out = "\"";
  for (const char c : field)
  {
    if (c == '"') out += '"'; // escape a quote by doubling it
    out += c;
  }
  out += '"';
  return out;
}

/// Write the report table (peptide, source peptide name, matched protein, matched index) to @p filename; returns false if the file could not be written
bool writeMapping(const string& filename, const FASTAData& proteins, const FASTAData& peptides,
                  const vector<vector<MappingRow>>& hits_per_protein)
{
  ofstream out(filename, ios::binary); // binary: we take care of the line endings ourselves
  if (!out.is_open())
  {
    cerr << "Error opening file for writing: " << filename << endl;
    return false;
  }
  // peptides are hit in random order, so escaping their names once up front beats escaping them per row
  vector<string> pep_names;
  pep_names.reserve(peptides.ids.size());
  for (const auto& id : peptides.ids) pep_names.push_back(csvEscape(id));

  string buffer; // collecting many rows before writing is much faster than streaming each field
  buffer.reserve(1024 * 1024);
  buffer += "peptide,peptide_name,protein,index\n"; // 'index' is the 0-based start position of the peptide within the protein

  for (size_t i = 0; i < hits_per_protein.size(); ++i)
  {
    string prot_id = csvEscape(proteins.ids[i]);
    for (const MappingRow& row : hits_per_protein[i])
    {
      buffer += peptides.sequences[row.peptide_index];
      buffer += ',';
      buffer += pep_names[row.peptide_index]; // which entry of the peptide FASTA did this hit come from?
      buffer += ',';
      buffer += prot_id;
      buffer += ',';
      buffer += to_string(row.position);
      buffer += '\n';
    }
    if (buffer.size() > 1024 * 1024)
    {
      out.write(buffer.data(), buffer.size());
      buffer.clear();
    }
  }
  out.write(buffer.data(), buffer.size());
  out.close();
  return out.good();
}

int main(int argc, char** argv)
{
  if (argc < 3) {
    std::cerr << "Usage: " << argv[0] << " </path/to/proteinDB.fasta> </path/to/peptides.fasta> [<nr_threads>] [<aaa_max>=0] [<mm_max>=0] [<mapping.csv>]\n";
    return 1;
  }
  string fasta_proteins = argv[1];
  string fasta_peptides = argv[2];
  int nr_threads = argc >= 4 ? atoi(argv[3]) : 1; // number of threads to use, default is 1
  int aaa_max = argc >= 5 ? atoi(argv[4]) : 0;  // maximum number of ambiguous amino acids allowed in a hit
  int mm_max = argc >= 6 ? atoi(argv[5]) : 0;  // maximum number of mismatches allowed in a hit
  string out_mapping = argc >= 7 ? argv[6] : "mapping.csv"; // where to write the report table


  Timer total_time;

  Timer load_time;
  auto proteins = readFASTA(fasta_proteins, "protein_");
  auto peptides = readFASTA(fasta_peptides, "peptide_");
  std::cout << "Loaded " << proteins.size() << " proteins and " << peptides.size() << " peptides in " << load_time.elapsed() << " seconds.\n";

  Timer timer;
  OpenMS::ACTrie ac_trie(aaa_max, mm_max);
  bool peptide_has_X{ false }; // if any peptide contains an 'X', we switch off protein-X splitting (see below)

  for (const auto& peptide : peptides.sequences)
  {
    if (peptide.find('X') != std::string::npos)
    {
      peptide_has_X = true; // if any peptide has an 'X', we cannot split proteins at 'X'
    }
    ac_trie.addNeedle(peptide);
  }
  std::cout << "Ambiguous peptides detected? " << (peptide_has_X ? "YES\n" : "NO\n");
  ac_trie.compressTrie();
  std::cout << "trie has " << ac_trie.size() << " nodes after compression\n";
  auto construct_time = timer.elapsed();
  std::cout << "Constructed ACTrie with " << ac_trie.getNeedleCount() << " needles in " << construct_time << " seconds.\n";

  timer.reset();
  const std::string jumpX(aaa_max + mm_max + 1, 'X'); // jump over stretches of 'X' which cost a lot of time; +1 because AXXA is a valid hit for aaa_max == 2 (cannot split it)

  int prot_count = proteins.size();
  PeptideHitsStats stats;
  // one result vector per protein; each is written by a single thread only (see the OMP for below),
  // which keeps the output order deterministic (i.e. independent of the number of threads)
  vector<vector<MappingRow>> hits_per_protein(prot_count);
  omp_set_num_threads(nr_threads); // set number of threads for OpenMP
  #pragma omp parallel
  {
    OpenMS::ACTrieState ac_state;
    PeptideHitsStats stats_threads;

    // search all peptides in each protein
    #pragma omp for schedule(dynamic) nowait
    for (int i = 0; i < prot_count; ++i)
    {
      const auto& prot_seq = proteins.sequences[i];
      auto& rows = hits_per_protein[i];

      // check if there are stretches of 'X' in the protein, but not in the peptide
      //if (0) // !peptide_has_X && prot_seq.find('X') != string::npos)  // skip this for now; complicates comparison
      if (size_t offset; !peptide_has_X && (offset = prot_seq.find('X')) != string::npos)
      {
        --offset; // re-find the first 'X'
        //std::cout << jumpX << " in protein " << proteins.sequences[i] << "?\n";
          // create chunks of the protein (splitting it at stretches of 'X..X') and feed them to AC one by one
        size_t start = 0;
        while ((offset = prot_seq.find(jumpX, offset + 1)) != std::string::npos)
        {
          //std::cout << "found X..X at " << start << "..." << offset << '\n';
          //std::cout << "substr: " << start << "..." << offset + jumpX.size() - start << "\n";
          // 'start' is the offset of this chunk within the full protein, i.e. hit positions need to be shifted by it
          search(ac_trie, ac_state, prot_seq.substr(start, offset + jumpX.size() - start - 1), start, rows, stats_threads);
          // skip ahead while we encounter more X...
          while (offset + jumpX.size() < prot_seq.size() && prot_seq[offset + jumpX.size()] == 'X') ++offset;
          start = offset + 1;
          //std::cout << "  new start: " << start << "\n";
        }
        // last chunk
        if (start < prot_seq.size())
        {
          //std::cout << "found X..X at " << start << "..." << offset << '\n';
          //std::cout << "substr: " << start << "..." << offset + jumpX.size() - start << "\n";
          search(ac_trie, ac_state, prot_seq.substr(start), start, rows, stats_threads);
        }
      }
      else // search the whole protein at once
      {
        search(ac_trie, ac_state, prot_seq, 0, rows, stats_threads);
      }
    } // end parallel FOR

    // join results
    #pragma omp critical(PeptideIndexer_joinAC)
    {
      stats.merge(stats_threads);
    }
  } // end omp parallel


  auto search_time = timer.elapsed();

  Timer write_time;
  const bool write_ok = writeMapping(out_mapping, proteins, peptides, hits_per_protein);
  std::cout << "Wrote mapping report '" << out_mapping << "' with " << stats.total_peptides << " rows in " << write_time.elapsed() << " seconds.\n";

  auto total_time_elapsed = total_time.elapsed();
  std::cout << "Found " << stats.total_peptides << " peptides in " << prot_count << " proteins in " << search_time << " seconds (total time:" << total_time_elapsed << ").\n";
  std::cout << "Average time per hit: " << (search_time / stats.total_peptides) * 1000.0 << " ms\n";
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

  return write_ok ? 0 : 1;
}
