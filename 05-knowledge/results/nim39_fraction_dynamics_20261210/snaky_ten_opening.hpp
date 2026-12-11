#pragma once

// Included after the late geometry and marked obstruction procedures.
namespace snaky_opening {
using snaky_marked::marked4;
using snaky_marked::Pre3;
using snaky_marked::pre_by_key;
using snaky_marked::pre_win3;
struct Deck {
  set<Shape> cores;
  Index idx;
};
array<Deck, 11> decks;
void set_deck(int turns, set<Shape> cores) {
  decks[turns].idx = index_cores(cores);
  decks[turns].cores = std::move(cores);
}
bool compute_covered(const Shape &a, int turns) {
  if (decks[turns].cores.empty())
    return false;
  auto &idx = decks[turns].idx;
  for (unsigned z = 1; z < (1u << a.size()); z++) {
    Key k;
    k.fill(unused);
    int i = countr_zero(z), j = 0;
    for (unsigned v = z; v; v &= v - 1)
      k[j++] = a[countr_zero(v)] - a[i];
    if (idx.full.contains(k))
      return true;
  }
  return false;
}
array<unordered_map<Key, bool, Hash>, 11> cover_cache;
bool covered(const Shape &a, int turns) {
  Key k = relative_key(a);
  auto &cache = cover_cache[turns];
  auto it = cache.find(k);
  if (it != cache.end())
    return it->second;
  if (cache.size() > 160000)
    cache.clear();
  bool result = compute_covered(a, turns);
  cache.emplace(k, result);
  return result;
}
const array<Shape, 4> urgent = {Shape{0, 1, 2}, Shape{0, 1, 3},
                                Shape{0, 1, 126}, Shape{0, 1, 127}};
bool separated_win4(const Shape &a) {
  if (a.size() != 6 || connected8(a))
    return false;
  // Use all 3+3 partitions directly, as late connectivity does not depend on a
  // nominal root.
  bool result = false;
  subsets(a, 3, [&](const Shape &one) {
    Shape two;
    for (auto x : a)
      if (!has(one, x))
        two.push_back(x);
    for (auto x : one)
      for (auto y : two)
        if (abs(row(x) - row(y)) <= 8 && abs(col(x) - col(y)) <= 8)
          return;
    auto ca = canonical(one), cb = canonical(two);
    bool f = false, g = false;
    for (auto &u : urgent) {
      f |= ca == canonical(u);
      g |= cb == canonical(u);
    }
    result |= f && g;
  });
  return result;
}
bool optimistic(const Shape &a, int t) {
  return covered(a, t) || (t == 4 && separated_win4(a));
}
// At five turns every live target meets an initial Maker cell. Two such
// target neighborhoods meet exactly when the old displacement lies in N-N.
set<int> support_differences;
void init_support_differences() {
  set<int> neighborhood;
  for (const auto &e : offsets)
    neighborhood.insert(e.begin(), e.end());
  for (int x : neighborhood)
    for (int y : neighborhood)
      support_differences.insert(x - y);
  assert(neighborhood.size() == 41 && support_differences.size() == 173);
}
int detachable_fourth(const Shape &a) {
  if (a.size() != 4)
    return unused;
  for (int z : a) {
    Shape main;
    bool close = false;
    for (int y : a)
      if (y != z) {
        main.push_back(y);
        close |= abs(row(z) - row(y)) <= 6 && abs(col(z) - col(y)) <= 6;
      }
    if (close)
      continue;
    // No five-turn core containing z can fit. Every promising next cell
    // must complete a four-cell core on the other three stones.
    bool joins = any_of(main.begin(), main.end(), [&](int y) {
      return support_differences.contains(y - z);
    });
    if (!joins) {
      auto choices = move_sites(main, decks[5].idx, 1);
      joins = any_of(choices.begin(), choices.end(), [&](int x) {
        return support_differences.contains(x - z);
      });
    }
    if (!joins)
      return z;
  }
  return unused;
}
// At seven turns a remote spare can be dropped if every possible winning
// response finishes the straight core on the other two and leaves the spare
// removable at six turns. Those two stones cannot win seven turns (deadline
// nine).
bool redundant_third(const Shape &a) {
  if (a.size() != 3 || covered(a, 6))
    return false;
  const auto choices = move_sites(a, decks[6].idx, 1, 1);
  for (int z : a) {
    Shape pair;
    for (int y : a)
      if (y != z)
        pair.push_back(y);
    if (any_of(pair.begin(), pair.end(), [&](int y) {
          return abs(row(z) - row(y)) <= 6 && abs(col(z) - col(y)) <= 6;
        }))
      continue;
    bool removable = true;
    for (int x : choices) {
      Shape core = pair;
      core.push_back(x);
      Shape child = a;
      child.push_back(x);
      sort(child.begin(), child.end());
      if (canonical(core) != Shape{0, 1, 2} || detachable_fourth(child) != z) {
        removable = false;
        break;
      }
    }
    if (removable)
      return true;
  }
  return false;
}
vector<Shape> components(const Shape &a) {
  vector<Shape> groups;
  unsigned pending = (1u << a.size()) - 1;
  while (pending) {
    unsigned s = pending & -pending;
    while (1) {
      auto old = s;
      for (int i = 0; i < int(a.size()); i++)
        if (s & (1u << i))
          for (int j = 0; j < int(a.size()); j++)
            if ((pending & (1u << j)) &&
                support_differences.contains(a[i] - a[j]))
              s |= 1u << j;
      if (s == old)
        break;
    }
    Shape q;
    for (unsigned v = s; v; v &= v - 1)
      q.push_back(a[countr_zero(v)]);
    groups.push_back(q);
    pending ^= s;
  }
  return groups;
}
// A distant Maker pass is chosen after the first new block, so that block
// cannot forbid it.
constexpr Point PASS = 30000;
Shape far_neighborhood(const Shape &a, int r) {
  set<int> s;
  for (auto x : a)
    for (int y = -r; y <= r; y++)
      for (int z = -r; z <= r; z++) {
        auto v = x + y * stride + z;
        if (!has(a, v))
          s.insert(v);
      }
  return {s.begin(), s.end()};
}
struct Transition {
  int x;
  Shape q;
};
using TK = pair<int, Key>;
map<TK, vector<Transition>> move_cache;
map<TK, Shape> support_cache;
const vector<Transition> &transitions(const Shape &a, int t) {
  TK signature{t, key(a)};
  auto it = move_cache.find(signature);
  if (it != move_cache.end())
    return it->second;
  Shape X;
  if (t >= 6 && covered(a, t - 1)) {
    assert(t == 6 || t == 7);
    if (t == 6) {
      set<int> interactive;
      for (int y : a)
        for (int d : support_differences)
          if (!has(a, y + d))
            interactive.insert(y + d);
      X.assign(interactive.begin(), interactive.end());
    } else {
      for (int x : far_neighborhood(a, 11)) {
        Shape q = a;
        q.push_back(x);
        sort(q.begin(), q.end());
        if (detachable_fourth(q) != x)
          X.push_back(x);
      }
    }
    X.push_back(PASS);
  } else {
    X = move_sites(a, decks[t - 1].idx, max(1, 6 - t), 1);
  }
  vector<Transition> result;
  for (auto x : X) {
    Shape q = a;
    if (x != PASS) {
      q.push_back(x);
      sort(q.begin(), q.end());
    }
    result.push_back({x, std::move(q)});
  }
  return move_cache.emplace(signature, std::move(result)).first->second;
}
const Shape &future(const Shape &a, int t) {
  TK signature{t, key(a)};
  auto it = support_cache.find(signature);
  if (it != support_cache.end())
    return it->second;
  set<int> s;
  if (t <= 5)
    s = live_sites(a, 6 - t);
  else
    for (auto &e : transitions(a, t)) {
      if (e.x != PASS)
        s.insert(e.x);
      const auto &v = future(e.q, t - 1);
      s.insert(v.begin(), v.end());
    }
  return support_cache.emplace(signature, Shape(s.begin(), s.end()))
      .first->second;
}
struct AK {
  int t;
  Key a;
  array<int16_t, 7> b;
  auto operator<=>(const AK &) const = default;
};
struct AHash {
  size_t operator()(const AK &k) const {
    size_t h = Hash{}(k.a) ^ k.t;
    for (auto x : k.b)
      h = (h ^ uint16_t(x)) * 1099511628211ULL;
    return h;
  }
};
// Canonicalize both colors under the same lattice isometry. Several
// orientations of a symmetric Maker set can give different Breaker words.
struct Frames {
  Key shape;
  vector<pair<int, int>> choices;
};
unordered_map<Key, Frames, Hash> frame_cache;
AK marked_key(const Shape &a, const Shape &b, int t) {
  auto raw = relative_key(a);
  auto it = frame_cache.find(raw);
  if (it == frame_cache.end()) {
    if (frame_cache.size() > 180000)
      frame_cache.clear();
    Frames f;
    for (int s = 0; s < 8; s++) {
      Shape q;
      for (int x : a)
        q.push_back(transform(x - a[0], s));
      sort(q.begin(), q.end());
      int origin = q[0];
      Key k = relative_key(q);
      if (f.choices.empty() || k < f.shape) {
        f.shape = k;
        f.choices.clear();
      }
      if (k == f.shape)
        f.choices.push_back({s, origin});
    }
    it = frame_cache.emplace(raw, std::move(f)).first;
  }
  AK k;
  k.t = t;
  k.a = it->second.shape;
  k.b.fill(unused);
  for (auto [s, origin] : it->second.choices) {
    Key marks;
    marks.fill(unused);
    for (size_t j = 0; j < b.size(); j++)
      marks[j] = transform(b[j] - a[0], s) - origin;
    sort(marks.begin(), marks.begin() + b.size());
    if (marks < k.b)
      k.b = marks;
  }
  return k;
}
unordered_map<AK, bool, AHash> memo;
long long queries[11]{};
int top_t = 0;
int root_hint = unused;
bool literal_three = false;
bool solve(const Shape &, int, const Shape &);
bool core_solve(const Shape &a, int t, const Shape &B) {
  queries[t]++;
  if (t < top_t && !optimistic(a, t))
    return false;
  if (t < top_t && B.empty())
    return true;
  if (t == 6 && !B.empty()) {
    int z = detachable_fourth(a);
    if (z != unused) {
      Shape local = a;
      local.erase(find(local.begin(), local.end(), z));
      return solve(local, t, B);
    }
  }
  if (t >= 5 && optimistic(a, t - 1) && (B.empty() || solve(a, t - 1, B)))
    return true;
  if (t == 4) {
    for (int b : B) {
      auto k = marked_key(a, {b}, 4);
      Shape local(k.a.begin(), k.a.begin() + size_key(k.a));
      if (!marked4(local, k.b[0], decks[3].idx))
        return false;
    }
    if (B.size() == 1)
      return true;
  }
  if (t == 3) {
    if (literal_three)
      return wins3_edges(residuals(a), B);
    auto k = marked_key(a, B, 3);
    const Pre3 &p = pre_by_key(k.a);
    if (B.size() <= 2)
      return pre_win3(p, k.b[0], k.b[1]);
    for (size_t i = 0; i < B.size(); i++)
      for (size_t j = 0; j < i; j++)
        if (!pre_win3(p, k.b[i], k.b[j]))
          return false;
    Shape local(k.a.begin(), k.a.begin() + size_key(k.a));
    Shape marks(k.b.begin(), k.b.begin() + B.size());
    return wins3_edges(residuals(local), marks);
  }
  if (t == 5) {
    auto parts = components(a);
    if (parts.size() > 1) {
      for (const auto &part : parts)
        if (part.size() >= 4 && solve(part, t, B))
          return true;
      return false;
    }
  }
  if (t <= 4 && completed(a))
    return true;
  auto &kids = transitions(a, t);
  if (kids.size() <= 1 && (kids.empty() || kids.front().x != PASS))
    return false;
  vector<const Transition *> live_kids;
  for (auto &e : kids)
    if ((e.x == PASS || !has(B, e.x)) && solve(e.q, t - 1, B))
      live_kids.push_back(&e);
  if (live_kids.size() <= 1 &&
      (live_kids.empty() || live_kids.front()->x != PASS))
    return false;
  Shape probes;
  for (int j = 0; j < min(2, int(live_kids.size())); j++)
    if (live_kids[j]->x != PASS)
      probes.push_back(live_kids[j]->x);
  if (t == top_t && t >= 8 && B.empty()) {
    set<Key> seen;
    for (int v : probes)
      seen.insert(marked_key(a, {v}, t).b);
    for (int v : far_neighborhood(a, 1))
      if (seen.insert(marked_key(a, {v}, t).b).second)
        probes.push_back(v);
  }
  for (int probe : probes) {
    Shape more = B;
    more.push_back(probe);
    bool survives = false;
    for (auto ptr : live_kids)
      if (ptr->x != probe && solve(ptr->q, t - 1, more)) {
        survives = true;
        break;
      }
    if (!survives) {
      if (t == top_t && B.empty())
        root_hint = probe;
      return false;
    }
  }
  // A preliminary Breaker cell works only if it defeats every viable Maker
  // response.
  bool first = true;
  Shape fails;
  for (auto ptr : live_kids) {
    auto &e = *ptr;
    Shape tests;
    if (first) {
      tests = future(e.q, t - 1);
      if (e.x != PASS && !has(tests, e.x))
        tests.push_back(e.x);
    } else
      tests = fails;
    Shape bad;
    for (auto b : tests)
      if (!has(B, b)) {
        Shape more = B;
        more.push_back(b);
        if (b == e.x || !solve(e.q, t - 1, more))
          bad.push_back(b);
      }
    fails = std::move(bad);
    first = false;
    if (fails.empty())
      return true;
  }
  if (t == top_t && B.empty() && !fails.empty())
    root_hint = fails[0];
  return false;
}
bool solve(const Shape &a, int t, const Shape &input) {
  if (t < top_t && !optimistic(a, t))
    return false;
  if (t < top_t && input.empty())
    return true;
  // Earlier blocks outside every surviving continuation are equivalent to
  // passes.
  Shape b;
  if (!input.empty()) {
    const auto &u = future(a, t);
    for (auto y : input)
      if (binary_search(u.begin(), u.end(), y))
        b.push_back(y);
  }
  sort(b.begin(), b.end());
  b.erase(unique(b.begin(), b.end()), b.end());
  AK k = marked_key(a, b, t);
  if (t < top_t || !b.empty()) {
    auto it = memo.find(k);
    if (it != memo.end())
      return it->second;
    // An actual defense with fewer earlier blocks remains a defense here.
    if (b.size() >= 2)
      for (size_t lost = 0; lost < b.size(); ++lost) {
        AK subset = k;
        for (size_t j = lost; j + 1 < b.size(); ++j)
          subset.b[j] = subset.b[j + 1];
        subset.b[b.size() - 1] = unused;
        auto prior = memo.find(subset);
        if (prior != memo.end() && !prior->second)
          return false;
      }
  }
  bool f = core_solve(a, t, b);
  if (memo.size() > 1200000)
    memo.clear();
  memo.emplace(k, f);
  return f;
}
// Extract an explicit opening denial from a losing two- or one-stone root.
// The first viable child bounds all physical first blocks that can kill it.
int first_defender(const Shape &a, int t) {
  const auto &children = transitions(a, t);
  Shape possible;
  for (const auto &e : children)
    if (solve(e.q, t - 1, {})) {
      possible = future(e.q, t - 1);
      if (e.x != PASS)
        possible.push_back(e.x);
      break;
    }
  if (possible.empty()) {
    int v = 0;
    while (has(a, v))
      ++v;
    return v;
  }
  sort(possible.begin(), possible.end(), [&](int b, int c) {
    auto radius = [&](int x) {
      return max(abs(row(x) - row(a[0])), abs(col(x) - col(a[0])));
    };
    return radius(b) != radius(c) ? radius(b) < radius(c) : b < c;
  });
  for (int b : possible)
    if (!has(a, b)) {
      bool survives = false;
      for (const auto &e : children)
        if (e.x != b && solve(e.q, t - 1, {b})) {
          survives = true;
          break;
        }
      if (!survives)
        return b;
    }
  throw runtime_error("losing opening has no physical defender");
}
int opening_run(int argc, char **argv) {
  init();
  init_support_differences();
  if (argc < 6)
    return 2;
  top_t = atoi(argv[1]);
  if (top_t < 6 || top_t > 9 || argc < top_t + 1)
    return 2;
  for (int t = 3; t < top_t; t++)
    set_deck(t, loadcores(argv[t - 1]));
  const map<int, map<int, int>> known = {
      {3, {{4, 2}, {5, 28}, {6, 297}, {7, 3614}}},
      {4, {{4, 7}, {5, 152}, {6, 13145}}},
      {5, {{4, 28}, {5, 687}}},
      {6, {{3, 1}, {4, 159}}},
      {7, {{3, 6}}}};
  for (auto &[t, wanted] : known) {
    if (t >= top_t)
      continue;
    map<int, int> counts;
    for (const auto &c : decks[t].cores)
      counts[c.size()]++;
    if (counts != wanted)
      throw runtime_error("incomplete Snaky opening catalogue");
  }
  int pos = top_t - 1;
  int max_sites = 10 - top_t;
  set<Shape> ss;
  for (auto &f : decks[top_t - 1].cores)
    for (size_t i = 0; i < f.size(); i++) {
      auto q = f;
      q.erase(q.begin() + i);
      ss.insert(canonical(q));
    }
  vector<Shape> roots(ss.begin(), ss.end());
  sort(roots.begin(), roots.end(), [](auto &a, auto &b) {
    return a.size() != b.size() ? a.size() < b.size() : a < b;
  });
  int start = atoi(argv[pos]), stop = atoi(argv[pos + 1]);
  if (stop < 0)
    stop = roots.size();
  if (start < 0 || start > stop || stop > int(roots.size()))
    return 2;
  const bool verify_block = argc > pos + 2 && string(argv[pos + 2]) == "verify";
  int supplied_block = unused;
  if (verify_block) {
    if (top_t != 8 || stop != start + 1 || argc != pos + 5)
      return 2;
    supplied_block = atoi(argv[pos + 3]) * stride + atoi(argv[pos + 4]);
    // Cross-check the discovered geometric defense against every continuation,
    // using the coordinate version of marked four and direct three-turn tactics.
    snaky_marked::use_compact_supports = false;
    literal_three = true;
  }
  set<Shape> pool;
  auto enter = [&](Shape q) { pool.insert(canonical(q)); };
  for (int j = start; j < stop; j++) {
    auto k = roots[j];
    enter(k);
    if (top_t >= 6 && int(k.size()) < max_sites) {
      assert(int(k.size()) + 1 == max_sites && (top_t == 6 || top_t == 7));
      for (auto x : far_neighborhood(k, top_t == 6 ? 16 : 18)) {
        auto q = k;
        q.push_back(x);
        enter(q);
      }
    }
  }
  set<Shape> wins;
  for (auto &a : pool) {
    root_hint = unused;
    if (move_cache.size() + support_cache.size() > 160000) {
      move_cache.clear();
      support_cache.clear();
    }
    if (top_t == 6) {
      // The nine-deadline classification gives the unique three-stone six-turn
      // core.
      bool straight = false;
      subsets(a, 3, [&](const Shape &q) {
        straight |= (canonical(q) == Shape{0, 1, 2});
      });
      if (straight) {
        if (a.size() == 3)
          wins.insert(a);
        continue;
      }
      if (a.size() <= 3)
        continue;
      if (detachable_fourth(a) != unused)
        continue;
    }
    if (top_t == 7 && redundant_third(a))
      continue;
    if ((top_t == 7 && a.size() <= 2) || (top_t == 8 && a.size() <= 1))
      continue;
    if (verify_block) {
      if (has(a, supplied_block))
        throw runtime_error("opening denial is on an occupied cell");
      int replies = 0;
      for (const auto &option : transitions(a, top_t)) {
        if (option.x == supplied_block)
          continue;
        ++replies;
        if (solve(option.q, top_t - 1, {supplied_block}))
          throw runtime_error("a Maker reply defeats the supplied opening block");
      }
      cout << "verified block " << row(supplied_block) << " " << col(supplied_block)
           << " against " << replies << " live Maker replies\n";
      continue;
    }
    // At six turns the only smaller core is the straight triple already
    // handled above. The nine-deadline lower bound excludes every other
    // proper subset at each remaining opening charge.
    if (solve(a, top_t, {}))
      wins.insert(a);
    else if (top_t >= 8 && (top_t == 9 || argc > pos + 2)) {
      int b = root_hint == unused ? first_defender(a, top_t) : root_hint;
      cout << "defend";
      for (int x : a)
        cout << " " << x;
      cout << " block row " << row(b) << " column " << col(b) << "\n";
    }
  }
  map<int, int> nc, nw;
  for (auto &a : pool)
    nc[a.size()]++;
  for (auto &a : wins)
    nw[a.size()]++;
  cout << "range " << start << " " << stop << " of " << roots.size()
       << " nodes";
  for (int t = 3; t <= top_t; t++)
    cout << " " << queries[t];
  cout << "\n";
  for (auto [n, v] : nc)
    cout << "candidates " << n << " " << v << "\n";
  for (auto [n, v] : nw)
    cout << "minimal " << n << " " << v << "\n";
  for (auto &a : wins) {
    cout << "W";
    for (auto x : a)
      cout << " " << x;
    cout << "\n";
  }
  return 0;
}

} // namespace snaky_opening
