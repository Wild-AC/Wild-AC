#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN
#include "doctest.h"
#include "../AhoCorasickAmbiguous.h"

#include <algorithm>
#include <string>
#include <tuple>
#include <vector>

// Support for Hit comparison
namespace AC {
  bool operator==(const AC::Hit& a, const AC::Hit& b) noexcept
  {
    return a.needle == b.needle && a.query_pos == b.query_pos;
  }
}

// Utility to run trie search and collect hits
static std::vector<AC::Hit> runSearch(const std::vector<std::string>& needles,
                                      const std::string& haystack,
                                      uint32_t max_aaa)
{
  AC::ACTrie trie(needles, max_aaa);
  AC::ACTrieState state;
  state.setQuery(haystack);

  std::vector<AC::Hit> hits;
  while (trie.nextHits(state))
  {
    hits.insert(hits.end(), state.hits.begin(), state.hits.end());
  }
  return hits;
}

static std::vector<AC::Hit> sortHits(std::vector<AC::Hit> hits)
{
  std::sort(hits.begin(), hits.end(), [](const AC::Hit& a, const AC::Hit& b)
  {
    return std::tie(a.needle, a.query_pos) < std::tie(b.needle, b.query_pos);
  });
  return hits;
}

TEST_CASE("valid construction and size")
{
  const std::vector<std::string> needles {"A", "BC"};
  AC::ACTrie trie(needles, 0);
  CHECK(trie.size() == 4);
}

TEST_CASE("invalid peptide throws")
{
  CHECK_THROWS(AC::ACTrie({"A*C"}, 0));
}

TEST_CASE("overlapping exact hits")
{
  const std::vector<std::string> needles {"A", "AA", "AAA"};
  const auto hits = runSearch(needles, "AAAA", 0);
  
  std::vector<AC::Hit> expected = {
    AC::Hit{"A", 0}, AC::Hit{"A", 1}, AC::Hit{"A", 2}, AC::Hit{"A", 3},
    AC::Hit{"AA", 0}, AC::Hit{"AA", 1}, AC::Hit{"AA", 2},
    AC::Hit{"AAA", 0}, AC::Hit{"AAA", 1}
  };
  
  CHECK(sortHits(hits) == sortHits(expected));
}

TEST_CASE("ambiguous B expands to D/N")
{
  const std::vector<std::string> needles {"DN"};
  
  SUBCASE("with sufficient budget")
  {
    const auto hits = runSearch(needles, "BN", 1);
    std::vector<AC::Hit> expected = { AC::Hit{"DN", 0} };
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
  AC::forAAInRange('A', 'V', [&](char aa)
    {
      const std::vector<std::string> needles{ std::string("A") + aa + "C" };
      const auto hits = runSearch(needles, "AXC", 1);

      std::vector<AC::Hit> expected = { AC::Hit{std::string("A") + aa + "C", 0} };
      CHECK(sortHits(hits) == sortHits(expected));
    });
}

TEST_CASE("super mismatch $ matches anything")
{
  const std::vector<std::string> needles {"AC"};
  const auto hits = runSearch(needles, "$C", 1);
  
  std::vector<AC::Hit> expected = { AC::Hit{"AC", 0} };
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
    std::vector<AC::Hit> expected = { AC::Hit{"DE", 0} };
    CHECK(sortHits(hits) == sortHits(expected));
  }
}

TEST_CASE("complex example")
{
  const std::vector<std::string> needles{ "NQ", "ENQ", "ADQ", "ANQ"};
  const auto hits = runSearch(needles, "ABZNQ", 2);

  std::vector<AC::Hit> expected = {
    AC::Hit{"NQ", 1},  // scout
    AC::Hit{"ENQ", 2}, // scout
    AC::Hit{"ADQ", 0}, // scout
    AC::Hit{"ANQ", 0}, // scout
    AC::Hit{"NQ", 3}   // primary
  };

  CHECK(sortHits(hits) == sortHits(expected));
}

TEST_CASE("positions include skipped invalid chars")
{
  const std::vector<std::string> needles{ "AB" };
  const auto hits = runSearch(needles, "A*B", 0);

  // '*' is skipped as invalid, but positions are reported against the raw string
  std::vector<AC::Hit> expected = { AC::Hit{"AB", 1} };
  CHECK(sortHits(hits) == sortHits(expected));
}
