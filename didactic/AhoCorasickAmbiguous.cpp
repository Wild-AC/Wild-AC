// Copyright (c) 2002-present, FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Chris Bielow $
// --------------------------------------------------------------------------

#include "AhoCorasickAmbiguous.h"
#include <cassert>
#include <iostream>
#include <queue>
#include <tuple>

namespace AC
{
  /// Map ambiguous AA to expansion range (inclusive)
  inline constexpr std::tuple<char,char> _ambiguitiesOf(const char aa)
  {
    switch (aa)
    {
      case 'B': case 'b': return {'D', 'N'};
      case 'J': case 'j': return {'I', 'L'};
      case 'Z': case 'z': return {'E', 'Q'};
      case 'X': case 'x': return {'A', 'V'};
      case '$':            return {'A', 'X'};
      default:             return {'?', '?'};
    }
  }

  ACTrie::ACTrie(const std::vector<std::string>& needles, uint32_t max_aaa) : max_aaa_(max_aaa)
  { 
    buildTrie_(needles);
  }

  bool ACTrie::addNeedle_(const std::string& needle)
  {
    if (needle.empty())
    { // An empty needle would end at the root node, and buildTrie_() copies the needles of a node's suffix target into
      // that node -- since every suffix chain ends at the root, the empty needle would be reported as a hit at
      // virtually every text position. In the performance implementation the very same input makes the search collect
      // hits until memory runs out (see OpenMS issue #2987), so skip it here as well.
      // Note: unlike the performance implementation, this trie stores needles as strings (not by index), so nothing
      //       else needs to be kept in sync.
      std::cerr << "ACTrie: Skipping an empty peptide that was used as input.\n";
      return false;
    }

    Index cn {0}; // start at root
    for (char c : needle)
    {
      if (!isValidForPeptide(c))
      { // make sure invalid chars raise an exception
        throw std::string("Invalid amino acid: ") + c;
      }
      cn = addNode_(cn, c);
    }
    // ... and remember a needle ends here
    trie_[cn()].needles.push_back(needle);
    return true;
  }

  void ACTrie::buildTrie_(const std::vector<std::string>& needles)
  {
    //////////////////////////////////
    // build trie from needles
    //////////////////////////////////
    
    trie_.emplace_back(); // create root node
    size_t valid_needles {0};
    for (const auto& s : needles) 
    {
      valid_needles += addNeedle_(s);
    }

    //////////////////////////////////
    // traverse trie in breadth first search order to build suffix links
    //////////////////////////////////

    std::queue<Index> bfs_queue{ {0} }; // contains nodes in breadth first search order, starting from root node {0}

    while (!bfs_queue.empty())
    {
      Index current_index = bfs_queue.front();
      bfs_queue.pop();
      auto& node = trie_[current_index()];
      for (const auto child : node.children)
      {
        bfs_queue.push(child);
      }

      // build suffix link for current node
      if (node.parent() == 0) continue; // skip root and its direct children
      node.suffix = follow_(trie_[node.parent()].suffix(), node.edge);
      node.needles.insert(node.needles.end(), trie_[node.suffix()].needles.begin(), trie_[node.suffix()].needles.end()); // collect needles from suffix
    }

    std::cout << "\nBuild trie with " << trie_.size() << " nodes and " << valid_needles << " needles.\n";
  }

  bool ACTrie::nextHits(ACTrieState& state) const
  {
    state.hits.clear();
    for (char aa = state.nextValidAA(); isValid(aa); aa = state.nextValidAA())
    {
      auto new_pos = stepPrimary_(state.tree_pos, aa, state);
      std::cout << "Primary following edge " << aa << " from node " << state.tree_pos() << " to node " << new_pos() << "\n";
      state.tree_pos = new_pos;
      // deal with Scouts in queue (reads ahead in text)
      while (!state.scouts.empty())
      {
        // Note: 'sp' is held across stepScout_(), which may push new scouts onto the very same queue.
        //       This is only safe because std::queue defaults to a std::deque, where inserting at either
        //       end never invalidates references to existing elements. Re-specifying the queue with a
        //       std::vector container would turn this into a dangling reference on reallocation.
        ACScout& sp = state.scouts.front();
        // let scout traverse the tree until it dies. This might add new scouts to the queue.
        while (stepScout_(sp, state));
        state.scouts.pop();
      }
      if (addHits_(state.tree_pos, state.textPos(), state.hits))
      {
        return true;
      };
    }
    return !state.hits.empty();
  }

  Index ACTrie::addNode_(const Index index, const char label)
  {
    Index child = findChild_(index, label);
    if (child.isValid())
    {
      return child;
    }

    // create new node with parent index, label and depth
    trie_.emplace_back(index, label, trie_[index()].depth + 1);
    // add child to parent's child list
    child = Index::T(trie_.size() - 1);
    trie_[index()].children.push_back(child);
    return child;
  }


  bool ACTrie::addHits_(Index i, const size_t text_pos, std::vector<Hit>& hits) const
  {
    const auto& node = trie_[i()];
    for (const auto& needle : node.needles)
    {
      const auto text_start = text_pos - needle.length();
      hits.emplace_back(needle, text_start);
      std::cout << "!!! Hit found (primary): " << needle << " at text-position " << text_start << "\n";
    }
    return !node.needles.empty();
  }

  void ACTrie::addHitsScout_(Index i, const int min_patt_length, const size_t text_pos, std::vector<Hit>& hits) const
  {
    const auto& node = trie_[i()];
    for (const auto& needle : node.needles)
    { // we want the first AAA of the scout to be part of the hit; otherwise that hit will be reported by shorter sub-scouts or the Primary
      auto text_start = text_pos - needle.length();
      if (needle.length() <= min_patt_length)
      {
        std::cout << "!!! Hit SKIPPED (Scout), since AAA is not included: " << needle << " at text-position " << text_start << "\n";
        continue;
      }
      std::cout << "!!! Hit found (Scout): " << needle << " at text-position " << text_start << "\n";
      hits.emplace_back(needle, text_start);
    }
  }
  
  Index ACTrie::follow_(const Index i, const char aa) const
  {
    Index ch = findChild_(i, aa);
    // has direct child (could also be an ambiguous AA - we don't care as long as a needle did contain that character)
    if (ch.isValid())
    {
      return ch;
    }

    // no direct child; are we at root?
    if (i() == 0)
    {
      return 0;
    }
      
    // follow from the suffix...
    Index suf = trie_[i()].suffix;
    assert(suf.isValid());
    return follow_(suf, aa);
  }

  ScoutMove ACTrie::followScout_(ACScout& scout, const char edge, ACTrieState& state) const
  {
    // let scout follow the original edge
    auto start_pos = scout.tree_pos;
    Index j = follow_(start_pos, edge);
    const int new_depth = int(trie_[j()].depth);
    // did we loose a prefix?              old-depth                         new depth
    const int up_count = int(trie_[start_pos()].depth) - new_depth + 1;
    if (up_count >= scout.max_prefix_loss_leftover)
    { // scout is dead because it lost its AAA/MM
      return ScoutMove{edge, start_pos, j, up_count, true};
    }
    // update the prefix length
    scout.max_prefix_loss_leftover -= up_count;
    scout.tree_pos = j;
    addHitsScout_(j, new_depth - scout.max_prefix_loss_leftover, scout.textPos(state), state.hits);
    return ScoutMove{ edge, start_pos, j, up_count, false };
  }

  Index ACTrie::stepPrimary_(const Index i, const char edge, ACTrieState& state) const
  {
    const bool consider_ambAA = max_aaa_ != 0;
    // AAA
    if (isAmbiguous(edge) && consider_ambAA)
    { // first try AAA's (since edge is AAA)
      char from, to;
      std::tie(from, to) = _ambiguitiesOf(edge);
      createScouts_(i, from, to, state, max_aaa_ - 1);
    }
  
    // Primary continues with the AA, no matter what it was...
    Index ch = findChild_(i, edge);

    // has direct child (could also be an ambiguous AA - we don't care as long as a needle did contain that character)
    if (ch.isValid())
    {
      return ch;
    }
    // are we at root?
    if (i() == 0)
    {
      return i;
    }
    // follow from the suffix...
    Index suf = trie_[i()].suffix;
    assert(suf.isValid());
    return follow_(suf, edge);
  }

  bool ACTrie::stepScout_(ACScout& scout, ACTrieState& state) const
  {
    for (char edge = scout.nextValidAA(); isValid(edge); edge = scout.nextValidAA())
    {
      const bool consider_ambAA = scout.max_aaa_leftover > 0;

      // AAA
      if (isAmbiguous(edge) && consider_ambAA)
      { // create scouts from this scout?
        char from, to;
        std::tie(from, to) = _ambiguitiesOf(edge);
        ACScout sp_temp = scout;
        --sp_temp.max_aaa_leftover;
        createSubScouts_(sp_temp, from, to, state);
      }

      // process the scout itself (adds hits, if any)
      auto r = followScout_(scout, edge, state);
      if (!r.died)
      {
        std::cout << " --> Scout successfully followed edge " << r.edge << " from node " << r.start_node() << " to node " << r.end_node() <<  '\n';
      }
      else
      {
        std::cout << " --> Scout died following edge " << r.edge << " from node " << r.start_node() << " to node " << r.end_node() << " (due to prefix loss of " << r.prefix_lost << ")\n";
        return false;
      }
    }
    return false; // end of query reached
  }

  void ACTrie::createScouts_(const Index i, const char fromAA, const char toAA, ACTrieState& state, const uint32_t aaa_left) const
  {
    forAAInRange(fromAA, toAA, [&](char aa)
    {
      Index scout_pos = follow_(i, aa);
      if (scout_pos() > 0)
      {
        const uint8_t depth = trie_[scout_pos()].depth;
        state.scouts.emplace(state.textPosIt(), scout_pos, aaa_left, depth);
        addHits_(scout_pos, state.scouts.back().textPos(state), state.hits);
        std::cout << "# Created scout following edge " << aa << " from node " << i() << " to node " << scout_pos() << '\n';
      }
      else
      {
        std::cout << "# No scout created following edge " << aa << " from node " << i() << " (ended in root)\n";
      }
    });
  }

  void ACTrie::createSubScouts_(const ACScout& prototype, const char fromAA, const char toAA, ACTrieState& state) const
  {
    std::cout << "## Creating sub-scouts from current scout at node " << prototype.tree_pos() << "...\n";
    forAAInRange(fromAA, toAA, [&](const char aa)
    {
      ACScout s(prototype);
      std::cout << "Sub-Scout created at node " << prototype.tree_pos() << ", exploring edge " << aa << " ...\n";
      const auto r = followScout_(s, aa, state);
      if (!r.died)
      {
        std::cout << " --> sub-scout reached node " << r.end_node() << " (will be put in scout queue)\n";
        state.scouts.push(std::move(s));
      }
      else
      {
        std::cout << " --> sub-scout died at node " << r.end_node() << " (due to prefix loss of " << r.prefix_lost << ")\n";
      }
    });
    std::cout << "## End sub-scout creation\n";
  }

  Index ACTrie::findChild_(Index parent, char child_label) const
  {
    for (Index child : trie_[parent()].children)
    {
      if (trie_[child()].edge == child_label)
        return child;
    }
    return Index {};
  }

  void ACTrieState::setQuery(const std::string& haystack)
  {
    hits.clear();
    query_ = haystack;
    it_q_ = &query_[0];
    tree_pos = 0;
    while (!scouts.empty())
    {
      scouts.pop();
    }
  }

  size_t ACTrieState::textPos() const
  {
    return std::distance(&query_[0], it_q_);
  }

  const char* ACTrieState::textPosIt() const
  {
    return it_q_;
  }

  const std::string& ACTrieState::getQuery() const
  {
    return query_;
  }

  char ACTrieState::nextValidAA()
  {
    return AC::nextValidAA(it_q_);
  }

  ACScout::ACScout(const char* query_pos, Index tree_pos, uint8_t max_aa, uint8_t max_prefix_loss) :
      it_query(query_pos), tree_pos(tree_pos), max_aaa_leftover(max_aa), max_prefix_loss_leftover(max_prefix_loss) {}

  size_t ACScout::textPos(const ACTrieState& state) const
  {
    return std::distance(&state.query_[0], it_query);
  }

  char ACScout::nextValidAA()
  {
    return AC::nextValidAA(it_query);
  }

  char nextValidAA(const char*& it_q)
  {
    char res = '?'; // invalid
    while (*it_q != '\0')
    {
      res = *it_q;
      ++it_q;
      if (isValid(res))
      {
        break;
      }
    }
    return res;
  }

} // namespace AC
