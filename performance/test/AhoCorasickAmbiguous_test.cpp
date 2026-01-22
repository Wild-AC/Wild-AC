#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "../AhoCorasickAmbiguous.h"

#include <algorithm>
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
    const auto hits = runSearch(needles, "BZ", 1);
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
