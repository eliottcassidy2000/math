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
bool covered(const Shape &a, int turns) {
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
            if ((pending & (1u << j)) && abs(row(a[i]) - row(a[j])) <= 8 &&
                abs(col(a[i]) - col(a[j])) <= 8)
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
    X = far_neighborhood(a, t == 6 ? 8 : 11);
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
unordered_map<AK, bool, AHash> memo;
long long queries[11]{};
int top_t = 0;
bool solve(const Shape &, int, const Shape &);
bool core_solve(const Shape &a, int t, const Shape &B) {
  queries[t]++;
  if (t < top_t && !optimistic(a, t))
    return false;
  if (t < top_t && B.empty())
    return true;
  if (t >= 5 && optimistic(a, t - 1) && (B.empty() || solve(a, t - 1, B)))
    return true;
  if (t == 4) {
    for (auto b : B)
      if (!marked4(a, b, decks[3].idx))
        return false;
    if (B.size() == 1)
      return true;
  }
  if (t == 3) {
    if (B.size() <= 2) {
      const Pre3 &p = pre_by_key(relative_key(a));
      int shift = a[0];
      return pre_win3(p, B.empty() ? unused : B[0] - shift,
                      B.size() < 2 ? unused : B[1] - shift);
    }
    const Pre3 &p = pre_by_key(relative_key(a));
    int shift = a[0];
    for (int i = 0; i < int(B.size()); i++)
      for (int j = 0; j < i; j++)
        if (!pre_win3(p, B[i] - shift, B[j] - shift))
          return false;
    auto E = residuals(a);
    return wins3_edges(E, B);
  }
  if (t == 5 && !connected8(a)) {
    for (auto &part : components(a))
      if (part.size() >= 4 && solve(part, t, B))
        return true;
    return false;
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
  for (int j = 0; j < min(2, int(live_kids.size())); j++) {
    int probe = live_kids[j]->x;
    if (probe == PASS)
      continue;
    Shape more = B;
    more.push_back(probe);
    bool survives = false;
    for (auto ptr : live_kids)
      if (ptr->x != probe && solve(ptr->q, t - 1, more)) {
        survives = true;
        break;
      }
    if (!survives)
      return false;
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
  return false;
}
bool solve(const Shape &a, int t, const Shape &input) {
  if (t < top_t && !optimistic(a, t))
    return false;
  if (t < top_t && input.empty())
    return true;
  // Earlier blocks outside every surviving continuation are equivalent to passes.
  Shape b;
  if (!input.empty()) {
    const auto &u = future(a, t);
    for (auto y : input)
      if (binary_search(u.begin(), u.end(), y))
        b.push_back(y);
  }
  sort(b.begin(), b.end());
  b.erase(unique(b.begin(), b.end()), b.end());
  AK k;
  k.t = t;
  k.a = relative_key(a);
  k.b.fill(unused);
  for (int i = 0; i < int(b.size()); i++)
    k.b[i] = b[i] - a[0];
  if (t < top_t || !b.empty()) {
    auto it = memo.find(k);
    if (it != memo.end())
      return it->second;
  }
  bool f = core_solve(a, t, b);
  if (memo.size() > 1200000)
    memo.clear();
  memo.emplace(k, f);
  return f;
}
int opening_run(int argc, char **argv) {
  init();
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
      {5, {{4, 28}, {5, 687}}}};
  for (auto &[t, wanted] : known) {
    map<int, int> counts;
    for (const auto &c : decks[t].cores)
      counts[c.size()]++;
    if (counts != wanted)
      throw runtime_error(
          "complete three-, four- and five-turn catalogues required");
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
      bool isolated = false;
      for (auto x : a) {
        bool near = false;
        for (auto y : a)
          if (x != y && abs(row(x) - row(y)) <= 11 &&
              abs(col(x) - col(y)) <= 11)
            near = true;
        isolated |= !near;
      }
      if (isolated)
        continue;
    }
    if ((top_t == 7 && a.size() <= 2) || (top_t == 8 && a.size() <= 1))
      continue;
    // At six turns the only smaller core is the straight triple already
    // handled above. The nine-deadline lower bound excludes every other
    // proper subset at each remaining opening charge.
    if (solve(a, top_t, {}))
      wins.insert(a);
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
