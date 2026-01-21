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
  /**
    @brief given an ambAA or the 'superAA' @p aaa, return a range of AA's which need to be explored.
  */
  inline constexpr std::tuple<AA,AA> _ambiguitiesOf(const AA aaa)
  {
    static_assert(++AA('D') == AA('N'));  // must be neighbors
    static_assert(++AA('E') == AA('Q'));  // must be neighbors
    static_assert(++AA('I') == AA('L'));  // must be neighbors
    // row of jump table must be B,J,Z,X,$:
    static_assert(++AA('B') == AA('J'));  // make sure the table is ordered as we expect
    static_assert(++AA('J') == AA('Z'));  // make sure the table is ordered as we expect
    static_assert(++AA('Z') == AA('X'));  // make sure the table is ordered as we expect
    static_assert(++AA('X') == AA('$'));  // make sure the table is ordered as we expect
    
    // jump table:                    start of Scouts 
    //                                         end of Scouts (including)
    constexpr const AA jump[5][2] = {{AA('D'), AA('N')},  // B = D,N
                                     {AA('I'), AA('L')},  // J = I,L
                                     {AA('E'), AA('Q')},  // Z = E,Q
                                     {AA('A'), AA('V')},  // X = A..V
                                     {AA('A'), AA('X')}}; // $ = A..X
    
    // which line of jump table do we need?
    const auto line = (aaa - AA('B'))();
    assert(aaa.isAmbiguous());
    return {jump[line][0], jump[line][1]};
  }

  ACTrie::ACTrie(const std::vector<std::string>& needles, uint32_t max_aaa) : max_aaa_(max_aaa)
  { 
    buildTrie_(needles);
  }

  void ACTrie::addNeedle_(const std::string& needle)
  {
    Index cn {0}; // start at root
    for (char c : needle)
    {
      AA aa(c);
      if (!aa.isValidForPeptide())
      { // make sure invalid chars raise an exception
        throw std::string("Invalid amino acid: ") + c;
      }
      cn = addNode_(cn, aa);
    }
    // mark last node as hit
    trie_[cn()].has_hit = 1;
    // ... and remember a needle ends here
    trie_[cn()].needles.push_back(needle);
  }

  void ACTrie::buildTrie_(const std::vector<std::string>& needles)
  {
    //////////////////////////////////
    // build trie from needles
    //////////////////////////////////
    
    trie_.emplace_back(); // create root node
    for (const auto& s : needles) 
    {
      addNeedle_(s);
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
      node.has_hit |= trie_[node.suffix()].has_hit;
    }

    /**
    auto printTrie = [&]() {
      int prev_depth = 0;
      for (size_t i = 0; i < trie_.size(); ++i)
      {
        if (prev_depth != (int)trie_[i].depth)
        {
          prev_depth = (int)trie_[i].depth;
          std::cout << " ***\n";
        }
        std::cout << "node " << i << " (edge " << trie_[i].edge.toChar() << ", depth " << (int)trie_[i].depth << ", hit "
                  << (int)trie_[i].has_hit << ", suffix " << trie_[i].suffix() << ", first child " << (int)trie_[i].first_child()
                  << '\n';
      }
    };
    */
  }

  bool ACTrie::nextHits(ACTrieState& state) const
  {
    state.hits.clear();
    std::vector<Hit>& hits = state.hits;
    for (AA aa = state.nextValidAA(); aa.isValid(); aa = state.nextValidAA())
    {
      state.tree_pos = stepPrimary_(state.tree_pos, aa, state);
      // deal with Scouts in queue: doing it now (instead of after the Primary ends) benefits from hot caches
      // and a lot less memory (since only hits from current Scouts are found)
      while (!state.scouts.empty())
      {
        ACScout& sp = state.scouts.front();
        // let scout traverse the tree until it dies. This might add new scouts to the queue.
        while (stepScout_(sp, state));
        state.scouts.pop();
      }
      if (addHits_(state.tree_pos, state.textPos(), hits))
      {
        return true;
      };
    }
    return false;
  }

  Index ACTrie::addNode_(const Index index, const AA label)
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
    size_t hits_before = hits.size();
    // hits from current node; return true if going upstream has more hits..
    auto collect = [&]() {
      const auto& node = trie_[i()];
      if (!node.has_hit) return false;

      const auto needle_length = node.depth;
      const auto text_start = text_pos - needle_length;
      for (const auto needle_str : node.needles)
      {
        hits.emplace_back(needle_str, text_start);
        std::cout << "Primary found: " << needle_str << " at pos " << text_start << "\n";
      }
      return true;
    };

    // follow chain of suffix nodes until a node does not have hits anymore
    while (collect())
    {
      i = trie_[i()].suffix;
    }
    return hits_before != hits.size();
  }

  bool ACTrie::addHitsScout_(Index i, const ACScout& scout, const size_t text_pos, std::vector<Hit>& hits, const int current_scout_depths) const
  {
    size_t hits_before = hits.size();
    // hits from current node; return true if going upstream has more hits..
    auto collect = [&]() {
      const auto& node = trie_[i()];
      if (!node.has_hit) return false;

      const auto needle_length = node.depth;
      const auto text_start = text_pos - needle_length;
      // we want the first AAA of the scout to be part of the hit; otherwise that hit will be reported by shorter sub-scouts or the Primary
      if (current_scout_depths - needle_length >= scout.max_prefix_loss_leftover) 
      {
        return false;
      }
      for (const auto needle_str : node.needles)
      {
        hits.emplace_back(needle_str, text_start);
        std::cout << "Scout found: " << needle_str << " at pos " << text_start << "\n";
      }
      return true;
    };

    // follow chain of suffix nodes until a node does not have hits anymore
    while (collect())
    {
      i = trie_[i()].suffix;
    }
    return hits_before != hits.size();
  }
  
  Index ACTrie::follow_(const Index i, const AA aa) const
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

  bool ACTrie::followScout_(ACScout& scout, const AA edge, ACTrieState& state) const
  {
    // let scout follow the original edge
    Index j = follow_(scout.tree_pos, edge);
    const int new_depth = int(trie_[j()].depth);
    // did we loose a prefix?              old-depth                         new depth
    const int up_count = int(trie_[scout.tree_pos()].depth) - new_depth + 1;
    if (up_count >= scout.max_prefix_loss_leftover)
    { // scout is dead because it lost its AAA/MM
      std::cout << "Scout died following edge " << AAtoChar[edge()] << " from node " << scout.tree_pos() << " to node " << j() << "\n";
      return false;
    }
    // update the prefix length
    scout.max_prefix_loss_leftover -= up_count;
    scout.tree_pos = j;
    addHitsScout_(j, scout, scout.textPos(state), state.hits, new_depth);
    return true;
  }

  Index ACTrie::stepPrimary_(const Index i, const AA edge, ACTrieState& state) const
  {
    const bool consider_ambAA = max_aaa_ != 0;
    // AAA
    if (edge.isAmbiguous() && consider_ambAA)
    { // first try AAA's (since edge is AAA)
      const auto [from, to] = _ambiguitiesOf(edge); // e.g. [D,N] for B; i.e. create two scouts; Primary will follow 'B' (if exists in pattern; if not, it will end up in root)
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
    for (AA edge = scout.nextValidAA(); edge.isValid(); edge = scout.nextValidAA())
    {
      const bool consider_ambAA = scout.max_aaa_leftover > 0;

      // AAA
      if (edge.isAmbiguous() && consider_ambAA)
      { // create scouts from this scout?
        const auto [from, to] = _ambiguitiesOf(edge);
        ACScout sp_temp = scout;
        --sp_temp.max_aaa_leftover;
        createSubScouts_(sp_temp, from, to, state);
      }

      // process the scout itself (adds hits, if any)
      if (!followScout_(scout, edge, state)) return false;
    }
    return false; // end of query reached
  }

  void ACTrie::createScouts_(const Index i, const AA fromAA, const AA toAA, ACTrieState& state, const uint32_t aaa_left) const
  {
    for (AA aa = fromAA; aa <= toAA; ++aa)
    {
      Index scout_pos = follow_(i, aa); // call this using naive follow_(), which matches the exact char
      if (scout_pos() > 0) 
      { // not at root
        const uint8_t depth = trie_[scout_pos()].depth;
        auto new_scout = state.scouts.emplace(state.textPosIt(), // the master already points to the next AA, so scout can start there
                                               scout_pos,
                                               aaa_left,
                                               depth);
        // we might have found a hit already: report it
        addHits_(scout_pos, new_scout.textPos(state), state.hits);
        std::cout << "Created scout at node " << scout_pos() << " following edge " << AAtoChar[aa()] << "\n";
      }
      else
      {
        std::cout << "No scout created following edge " << AAtoChar[aa()] << " from node " << i() << " (ended in root)\n";
      }
    }
  }

  void ACTrie::createSubScouts_(const ACScout& prototype, const AA fromAA, const AA toAA, ACTrieState& state) const
  {
    for (AA aa = fromAA; aa <= toAA; ++aa)
    {
      ACScout s(prototype);
      if (followScout_(s, aa, state))   // adds hits if any
      { // scout survived following the edge
        state.scouts.push(std::move(s));
        std::cout << "Created sub-scout at node " << s.tree_pos() << " following edge " << AAtoChar[aa()] << "\n";
      }
      else
      {
        std::cout << "No sub-scout created following edge " << AAtoChar[aa()] << " from node " << prototype.tree_pos() << " (scout died)\n";
      }
    }
  }

  Index ACTrie::findChild_(Index parent, AA child_label) const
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

  AA ACTrieState::nextValidAA()
  {
    return AC::nextValidAA(it_q_);
  }

  ACScout::ACScout(const char* query_pos, Index tree_pos, uint8_t max_aa, uint8_t max_prefix_loss) :
      it_query(query_pos), tree_pos(tree_pos), max_aaa_leftover(max_aa), max_prefix_loss_leftover(max_prefix_loss) {}

  size_t ACScout::textPos(const ACTrieState& state) const
  {
    return std::distance(&state.query_[0], it_query);
  }

  AA ACScout::nextValidAA()
  {
    return AC::nextValidAA(it_query);
  }

  AA nextValidAA(const char*& it_q)
  {
    AA res {'?'}; // invalid
    while (*it_q != '\0')
    {
      res = AA(*it_q);
      ++it_q;
      if (res.isValid())
      {
        break;
      }
    }
    return res;
  }

} // namespace AC
