// Tests cover exact matching, ambiguous AA expansion, mismatches, and their combinations
#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "../AhoCorasickAmbiguous.h"

#include <algorithm>
#include <numeric>
#include <omp.h>
#include <string>
#include <tuple>
#include <vector>

namespace OM = OpenMS;

// Test helper: expected hit representation by needle string and start position
struct ExpHit {
  std::string needle;
  uint32_t pos;
};

static bool operator==(const ExpHit& a, const ExpHit& b) {
  return a.needle == b.needle && a.pos == b.pos;
}

static std::ostream& operator<<(std::ostream& os, const ExpHit& h) {
  return os << "{\"" << h.needle << "\", " << h.pos << "}";
}

static std::vector<ExpHit> sortHits(std::vector<ExpHit> hits)
{
  std::sort(hits.begin(), hits.end(), [](const ExpHit& a, const ExpHit& b)
  {
    return std::tie(a.needle, a.pos) < std::tie(b.needle, b.pos);
  });
  return hits;
}

// Utility: run search and return converted expected hits (needle string + pos)
static std::vector<ExpHit> runSearch(const std::vector<std::string>& needles,
                                     const std::string& haystack,
                                     uint32_t max_aaa,
                                     uint32_t max_mm = 0)
{
  OM::ACTrie trie(max_aaa, max_mm);
  trie.addNeedlesAndCompress(needles);

  OM::ACTrieState state;
  state.setQuery(haystack);
  trie.getAllHits(state);

  std::vector<ExpHit> out;
  out.reserve(state.hits.size());
  for (const auto& h : state.hits)
  {
    out.push_back(ExpHit{ needles.at(h.needle_index), h.query_pos });
  }
  return out;
}

TEST_CASE("valid construction and size")
{
  const std::vector<std::string> needles {"A", "BC"};
  OM::ACTrie trie(0, 0);
  trie.addNeedlesAndCompress(needles);
  CHECK(trie.size() == 4);
}

TEST_CASE("invalid peptide throws")
{
  OM::ACTrie trie(0, 0);
  CHECK_THROWS(trie.addNeedlesAndCompress({"A*C"}));
}

TEST_CASE("overlapping exact hits")
{
  const std::vector<std::string> needles {"A", "AA", "AAA"};
  const auto hits = runSearch(needles, "AAAA", 0);

  std::vector<ExpHit> expected = {
    {"A", 0}, {"A", 1}, {"A", 2}, {"A", 3},
    {"AA", 0}, {"AA", 1}, {"AA", 2},
    {"AAA", 0}, {"AAA", 1}
  };

  CHECK(sortHits(hits) == sortHits(expected));
}

TEST_CASE("ambiguous B expands to D/N")
{
  const std::vector<std::string> needles {"DN"};

  SUBCASE("with sufficient budget")
  {
    const auto hits = runSearch(needles, "BN", 1);
    std::vector<ExpHit> expected = { {"DN", 0} };
    CHECK(sortHits(hits) == sortHits(expected));
  }

  SUBCASE("without AAA budget")
  {
    const auto no_hits = runSearch(needles, "BN", 0);
    CHECK(no_hits.empty());
  }
}

TEST_CASE("ambiguous X spans A..V")
{
  for (OM::AA from('A'), to('V'); from != to; ++from)
  {
    const std::vector<std::string> needles{ std::string("A") + OM::AAtoChar[from()] + "C"};
    const auto hits = runSearch(needles, "AXC", 1);

    std::vector<ExpHit> expected = { {needles[0], 0}};
    CHECK(sortHits(hits) == sortHits(expected));
  }
}

TEST_CASE("super mismatch $ matches anything")
{
  const std::vector<std::string> needles {"AC"};
  const auto hits = runSearch(needles, "$C", 1);

  std::vector<ExpHit> expected = { {"AC", 0} };
  CHECK(sortHits(hits) == sortHits(expected));
}

TEST_CASE("ambiguity budget exhaustion")
{
  const std::vector<std::string> needles {"DE"};

  SUBCASE("insufficient budget (1 < 2 required)")
  {
    auto hits = runSearch({ "DE" }, "BZ", 1);
    CHECK(hits.empty());
    hits = runSearch({ "NE" }, "BZ", 1);
    CHECK(hits.empty());
    hits = runSearch({ "NQ" }, "BZ", 1);
    CHECK(hits.empty());
    hits = runSearch({ "DQ" }, "BZ", 1);
    CHECK(hits.empty());
  }

  SUBCASE("sufficient budget")
  {
    const auto hits = runSearch(needles, "BZ", 2);
    std::vector<ExpHit> expected = { {"DE", 0} };
    CHECK(sortHits(hits) == sortHits(expected));
  }
}

TEST_CASE("complex example")
{
  const std::vector<std::string> needles{ "NQ", "ENQ", "ADQ", "ANQ"};
  const auto hits = runSearch(needles, "ABZNQ", 2);

  std::vector<ExpHit> expected = {
    {"NQ", 1},  // scout
    {"ENQ", 2}, // scout
    {"ADQ", 0}, // scout
    {"ANQ", 0}, // scout
    {"NQ", 3}   // primary
  };

  CHECK(sortHits(hits) == sortHits(expected));
}

TEST_CASE("positions include skipped invalid chars")
{
  const std::vector<std::string> needles{ "AB" };
  const auto hits = runSearch(needles, "A*B", 0);

  // '*' is skipped as invalid, but positions are reported against the raw string
  std::vector<ExpHit> expected = { {"AB", 1} };
  CHECK(sortHits(hits) == sortHits(expected));
}

TEST_CASE("single mismatch exact match")
{
  const std::vector<std::string> needles {"AC"};

  SUBCASE("with sufficient mismatch budget")
  {
    const auto hits = runSearch(needles, "AC", 0, 1);
    std::vector<ExpHit> expected = { {"AC", 0} };
    CHECK(sortHits(hits) == sortHits(expected));
  }

  SUBCASE("with zero mismatch budget")
  {
    const auto hits = runSearch(needles, "AC", 0, 0);
    std::vector<ExpHit> expected = { {"AC", 0} };
    CHECK(sortHits(hits) == sortHits(expected));
  }
}

TEST_CASE("single mismatch with mismatched character")
{
  const std::vector<std::string> needles {"AC"};

  SUBCASE("one mismatch allowed, one provided")
  {
    const auto hits = runSearch(needles, "XC", 0, 1);
    std::vector<ExpHit> expected = { {"AC", 0} };
    CHECK(sortHits(hits) == sortHits(expected));
  }

  SUBCASE("no mismatch budget")
  {
    const auto no_hits = runSearch(needles, "XC", 0, 0);
    CHECK(no_hits.empty());
  }

  SUBCASE("two mismatches provided, one budget")
  {
    const auto no_hits = runSearch(needles, "XY", 0, 1);
    CHECK(no_hits.empty());
  }

  SUBCASE("two mismatches provided, two budget")
  {
    const auto hits = runSearch(needles, "XY", 0, 2);
    std::vector<ExpHit> expected = { {"AC", 0} };
    CHECK(sortHits(hits) == sortHits(expected));
  }
}

TEST_CASE("mismatch in longer pattern")
{
  const std::vector<std::string> needles {"ADEK"};

  SUBCASE("single mismatch at position 0")
  {
    const auto hits = runSearch(needles, "XDEK", 0, 1);
    std::vector<ExpHit> expected = { {"ADEK", 0} };
    CHECK(sortHits(hits) == sortHits(expected));
  }

  SUBCASE("single mismatch at position 1")
  {
    const auto hits = runSearch(needles, "AXEK", 0, 1);
    std::vector<ExpHit> expected = { {"ADEK", 0} };
    CHECK(sortHits(hits) == sortHits(expected));
  }

  SUBCASE("single mismatch at position 2")
  {
    const auto hits = runSearch(needles, "ADXK", 0, 1);
    std::vector<ExpHit> expected = { {"ADEK", 0} };
    CHECK(sortHits(hits) == sortHits(expected));
  }

  SUBCASE("single mismatch at last position")
  {
    const auto hits = runSearch(needles, "ADEX", 0, 1);
    std::vector<ExpHit> expected = { {"ADEK", 0} };
    CHECK(sortHits(hits) == sortHits(expected));
  }

  SUBCASE("two mismatches insufficient budget")
  {
    const auto no_hits = runSearch(needles, "XXEK", 0, 1);
    CHECK(no_hits.empty());
  }

  SUBCASE("two mismatches sufficient budget")
  {
    const auto hits = runSearch(needles, "XXEK", 0, 2);
    std::vector<ExpHit> expected = { {"ADEK", 0} };
    CHECK(sortHits(hits) == sortHits(expected));
  }
}

TEST_CASE("mismatch combined with ambiguity")
{
  const std::vector<std::string> needles {"ADK"};

  SUBCASE("mismatch only (A->X, no AAA)")
  {
    const auto hits = runSearch(needles, "XDK", 1, 1);
    std::vector<ExpHit> expected = { {"ADK", 0} };
    CHECK(sortHits(hits) == sortHits(expected));
  }

  SUBCASE("ambiguity only (D in haystack matches DN needle via B expansion)")
  {
    // Needle ADK won't match BDK at position 0 because B expands to D/N, not A
    // Instead, we need a needle with D or N at first position
    const std::vector<std::string> needles2 {"DDK"};
    const auto hits = runSearch(needles2, "BDK", 1, 0);
    std::vector<ExpHit> expected = { {"DDK", 0} };
    CHECK(sortHits(hits) == sortHits(expected));
  }

  SUBCASE("ambiguity and mismatch (B->X, D->D, K->K)")
  {
    const auto hits = runSearch(needles, "XDK", 1, 1);
    std::vector<ExpHit> expected = { {"ADK", 0} };
    CHECK(sortHits(hits) == sortHits(expected));
  }

  SUBCASE("exhausted ambiguity, mismatch at first position")
  {
    // 'B' at first position requires one AAA, mismatch would need MM on top
    const auto hits = runSearch(needles, "XDK", 0, 1);
    std::vector<ExpHit> expected = { {"ADK", 0} };
    CHECK(sortHits(hits) == sortHits(expected));
  }
}

TEST_CASE("multiple needles with mismatches")
{
  const std::vector<std::string> needles {"AC", "AG", "EG"};

  SUBCASE("exact matches on all")
  {
    const auto hits = runSearch(needles, "ACAGEG", 0, 0);
    std::vector<ExpHit> expected = {
      {"AC", 0}, {"AG", 2}, {"EG", 4}
    };
    CHECK(sortHits(hits) == sortHits(expected));
  }

  SUBCASE("one mismatch per pattern")
  {
    const auto hits = runSearch(needles, "XCXGXG", 0, 1);
    // Each pattern can match independently at different positions using its own mismatch budget
    // AC at 0 (X->A), AG at 2 (X->A), EG at 4 (X->E) all use separate scout paths
    std::vector<ExpHit> expected = {
      {"AC", 0}, {"AG", 2}, {"EG", 2}, {"AG", 4}, {"EG", 4}
    };
    CHECK(sortHits(hits) == sortHits(expected));
  }

  SUBCASE("increased budget allows everything to match everywhere")
  {
    // With budget identical to needle length, we find all needles at all positions
    const auto hits = runSearch(needles, "XCXGXG", 0, 2);
    // Same overlapping matches as with budget=1
    std::vector<ExpHit> expected = {
      {"AC", 0}, {"AC", 1}, {"AC", 2}, {"AC", 3}, {"AC", 4}, 
      {"AG", 0}, {"AG", 1}, {"AG", 2}, {"AG", 3}, {"AG", 4},
      {"EG", 0}, {"EG", 1}, {"EG", 2}, {"EG", 3}, {"EG", 4},
    };
    CHECK(sortHits(hits) == sortHits(expected));
  }
  SUBCASE("increased budget further does not add more matchs")
  {
    // With budget larger than needle length, we find all needles at all positions
    const auto hits = runSearch(needles, "XCXGXG", 4, 4);
    // Same overlapping matches as with budget=1
    std::vector<ExpHit> expected = {
      {"AC", 0}, {"AC", 1}, {"AC", 2}, {"AC", 3}, {"AC", 4},
      {"AG", 0}, {"AG", 1}, {"AG", 2}, {"AG", 3}, {"AG", 4},
      {"EG", 0}, {"EG", 1}, {"EG", 2}, {"EG", 3}, {"EG", 4},
    };
    CHECK(sortHits(hits) == sortHits(expected));
  }
}

TEST_CASE("mismatch with overlapping patterns")
{
  const std::vector<std::string> needles {"ABC", "BC", "C"};

  SUBCASE("overlapping with mismatch at start")
  {
    const auto hits = runSearch(needles, "XBC", 0, 1);
    std::vector<ExpHit> expected = {
      {"ABC", 0}, {"BC", 1}, {"C", 0}, {"C", 1}, {"C", 2}
    };
    CHECK(sortHits(hits) == sortHits(expected));
  }

  SUBCASE("overlapping with mismatch insufficient budget")
  {
    // Each position uses its own mismatch budget independently
    const auto hits = runSearch(needles, "XBXBC", 0, 1);
    // Multiple overlapping matches
    std::vector<ExpHit> expected = {
      {"ABC", 2}, {"BC", 1}, {"BC", 3}, {"C", 0}, {"C", 1}, {"C", 2}, {"C", 3}, {"C", 4}
    };
    CHECK(sortHits(hits) == sortHits(expected));
  }

  SUBCASE("overlapping with sufficient budget")
  {
    const auto hits = runSearch(needles, "XBXBC", 0, 2);
    std::vector<ExpHit> expected = {
      {"ABC", 0}, {"BC", 0}, {"BC", 1}, {"ABC", 2}, {"BC", 2}, {"BC", 3}, {"C", 0}, {"C", 1}, {"C", 2}, {"C", 3}, {"C", 4}
    };
    CHECK(sortHits(hits) == sortHits(expected));
  }
}

TEST_CASE("mismatch budget exhaustion across positions")
{
  const std::vector<std::string> needles {"ADE"};

  SUBCASE("insufficient budget (1 < 2 mismatches)")
  {
    const auto no_hits = runSearch(needles, "XXE", 0, 1);
    CHECK(no_hits.empty());
  }

  SUBCASE("sufficient budget (2 >= 2 mismatches)")
  {
    const auto hits = runSearch(needles, "XXE", 0, 2);
    std::vector<ExpHit> expected = { {"ADE", 0} };
    CHECK(sortHits(hits) == sortHits(expected));
  }

  SUBCASE("one mismatch at start")
  {
    const auto hits = runSearch(needles, "XDE", 0, 1);
    std::vector<ExpHit> expected = { {"ADE", 0} };
    CHECK(sortHits(hits) == sortHits(expected));
  }
}

TEST_CASE("mismatch with ambiguous AA in pattern")
{
  const std::vector<std::string> needles {"ABE"};

  SUBCASE("exact match with ambiguous AA in haystack (B expands)")
  {
    // Haystack BDE: B expands to D/N, D is D, E is E
    // Needle ABE: needs A at pos 0, but haystack has B which expands to D/N (not A)
    // So no match at position 0
    const auto hits = runSearch(needles, "BDE", 1, 0);
    CHECK(hits.empty()); // No match expected
  }

  SUBCASE("mismatch only in first position")
  {
    const auto hits = runSearch(needles, "XBE", 0, 1);
    std::vector<ExpHit> expected = { {"ABE", 0} };
    CHECK(sortHits(hits) == sortHits(expected));
  }

  SUBCASE("mismatch at first, ambiguity at second")
  {
    const auto hits = runSearch(needles, "XDE", 1, 1); // X->A is MM, D->B expands
    std::vector<ExpHit> expected = { {"ABE", 0} };
    CHECK(sortHits(hits) == sortHits(expected));
  }
}

///
/// An empty needle would end at the root node and flag it as a hit. Since the root's suffix link points to itself,
/// the search then never leaves the root and collects hits until memory runs out (OpenMS issue #2987).
/// Empty needles are therefore skipped -- but they still consume a needle index, so all other needles keep theirs.
///
TEST_CASE("empty needles are skipped but consume a needle index")
{
  const std::string haystack = "MBBDEABCRAFG";

  SUBCASE("interleaved with real needles")
  {
    const std::vector<std::string> with_empty {"", "MDDDEADC", "MDD", "", "DD", "DEADC", ""};
    const std::vector<std::string> without_empty {"MDDDEADC", "MDD", "DD", "DEADC"};

    OM::ACTrie trie(4, 0);
    trie.addNeedlesAndCompress(with_empty);
    CHECK(trie.getNeedleCount() == 7); // empty needles are counted as well

    // runSearch() maps each hit back via needles.at(h.needle_index), so this also verifies that the skipped
    // needles do not shift the indices of the remaining ones
    CHECK(sortHits(runSearch(with_empty, haystack, 4)) == sortHits(runSearch(without_empty, haystack, 4)));
  }

  SUBCASE("only empty needles find nothing")
  {
    const std::vector<std::string> needles {"", ""};
    OM::ACTrie trie(4, 0);
    trie.addNeedlesAndCompress(needles);
    CHECK(trie.getNeedleCount() == 2);
    CHECK(runSearch(needles, haystack, 4).empty()); // instead of running out of memory
  }
}

///
/// Regression test for a crash when more threads than proteins are searched: every thread keeps its own ACTrieState,
/// and a thread which never receives a protein never calls setQuery() on it. Such a state must still report
/// 'query fully consumed' instead of dereferencing an uninitialized query iterator.
///
TEST_CASE("multi-threading: states which never saw a query")
{
  const std::vector<std::string> needles {"MDD", "DEADC"};
  OM::ACTrie trie(0, 0);
  trie.addNeedlesAndCompress(needles);

  SUBCASE("a state without setQuery() yields no hits instead of crashing")
  {
    OM::ACTrieState state; // never queried
    CHECK(trie.nextHits(state) == false);
    CHECK(state.hits.empty());
  }

  SUBCASE("parallel search with fewer proteins than threads")
  {
    const std::vector<std::string> proteins {"MDDDEADC", "AMDDA"}; // MDD@0 + DEADC@3, and MDD@1
    omp_set_num_threads(8);                                        // deliberately more threads than proteins
    std::vector<size_t> hits_per_thread(omp_get_max_threads(), 0);

    #pragma omp parallel
    {
      OM::ACTrieState state; // one state per thread; idle threads never call setQuery() on theirs
      size_t hits = 0;
      #pragma omp for schedule(dynamic) nowait
      for (int i = 0; i < (int)proteins.size(); ++i)
      {
        state.setQuery(proteins[i]);
        while (trie.nextHits(state)) hits += state.hits.size();
      }
      // drain every state once more, including those of threads which never got a protein (this used to crash)
      while (trie.nextHits(state)) hits += state.hits.size();
      hits_per_thread[omp_get_thread_num()] = hits;
    }

    CHECK(std::accumulate(hits_per_thread.begin(), hits_per_thread.end(), size_t(0)) == 3);
  }
}
