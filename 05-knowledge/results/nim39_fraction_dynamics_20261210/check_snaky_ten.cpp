// Enumerate minimal Snaky seeds with at most seven stones and three Maker turns.
// Coordinates use row * 128 + column. All constructions are relative to the
// fixed six-cell copy or one of its finite geometric extensions.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using namespace std;
using Point = int;
using Shape = vector<Point>;
using Copy = array<Point, 6>;
using Key = array<int16_t, 7>;
constexpr int stride = 128;
constexpr int16_t unused = 32767;
// Within this search the column always lies in (-64,64), so negative
// offsets remain exact under addition and subtraction.
int col(Point x) {
  return ((x + 64) & 127) - 64;
}
int row(Point x) {
  return (x - col(x)) / stride;
}
Point transform(Point x, int s) {
  int a = row(x), b = col(x);
  if (s & 1)
    swap(a, b);
  if (s & 2)
    a = -a;
  if (s & 4)
    b = -b;
  return stride * a + b;
}
void align(Shape &a) {
  int r = 100, c = 100;
  for (Point x : a) {
    r = min(r, row(x));
    c = min(c, col(x));
  }
  for (auto &x : a)
    x -= r * stride + c;
  sort(a.begin(), a.end());
}
Shape canonical(const Shape &parts) {
  Shape best;
  for (int s = 0; s < 8; ++s) {
    Shape a = parts;
    for (auto &x : a)
      x = transform(x, s);
    align(a);
    if (best.empty() || a < best)
      best = a;
  }
  return best;
}
Key key(const Shape &a) {
  Key k;
  k.fill(unused);
  copy(a.begin(), a.end(), k.begin());
  return k;
}
struct Hash {
  size_t operator()(const Key &k) const {
    size_t z = 5381;
    for (auto t : k)
      z = (z ^ uint16_t(t)) * 1099511628211ULL;
    return z;
  }
};
int size_key(const Key &k) {
  return find(k.begin(), k.end(), unused) - k.begin();
}
vector<Copy> offsets;
unordered_map<uint32_t, vector<Copy>> by_triple;
uint32_t triple_code(int a, int b) {
  return (uint32_t(uint16_t(a)) << 16) | uint16_t(b);
}
const Shape base = {0, 1, 2, 3, 131, 132};
void init() {
  set<Copy> all;
  for (int s = 0; s < 8; s++) {
    Shape e = base;
    for (auto &v : e)
      v = transform(v, s);
    sort(e.begin(), e.end());
    for (auto x : e) {
      Copy q;
      for (int j = 0; j < 6; j++)
        q[j] = e[j] - x;
      all.insert(q);
    }
  }
  offsets.assign(all.begin(), all.end());
  for (auto &e : offsets)
    for (int i = 0; i < 6; i++)
      if (e[i] == 0)
        for (int j = i + 1; j < 6; j++)
          for (int k = j + 1; k < 6; k++)
            by_triple[triple_code(e[j], e[k])].push_back(e);
}
set<Copy> touching(const Shape &a) {
  set<Copy> out;
  for (auto x : a)
    for (auto e : offsets) {
      for (auto &v : e)
        v += x;
      out.insert(e);
    }
  return out;
}
bool has(const Shape &a, Point x) {
  return find(a.begin(), a.end(), x) != a.end();
}
template <typename F> void choose(const Shape &a, int n, int start, Shape &out, F &f) {
  if (!n) {
    f(out);
    return;
  }
  for (int i = start; i + n <= int(a.size()); i++) {
    out.push_back(a[i]);
    choose(a, n - 1, i + 1, out, f);
    out.pop_back();
  }
}
template <typename F> void subsets(const Shape &a, int n, F f) {
  Shape out;
  choose(a, n, 0, out, f);
}
// Form two physical five-cell partial copies with distinct missing cells,
// then delete the two placements Maker may still use to establish their fork.
vector<Shape> seeds() {
  set<Shape> forks, root;
  for (auto &e : touching(base)) {
    int meet = 0;
    for (auto x : e)
      meet += has(base, x);
    if (meet < 1 || meet > 4)
      continue;
    for (auto x : base)
      if (find(e.begin(), e.end(), x) == e.end())
        for (auto y : e)
          if (!has(base, y)) {
            set<int> sites(base.begin(), base.end());
            sites.insert(e.begin(), e.end());
            sites.erase(x);
            sites.erase(y);
            forks.insert(canonical(Shape(sites.begin(), sites.end())));
          }
  }
  for (auto &f : forks)
    subsets(f, int(f.size()) - 2, [&](const Shape &q) { root.insert(canonical(q)); });
  map<int, int> counts;
  for (auto &f : forks)
    counts[f.size()]++;
  for (auto [k, v] : counts)
    cout << "fork size " << k << " " << v << "\n";
  return {root.begin(), root.end()};
}
struct Residual {
  int n = 0;
  array<Point, 3> v = {};
  bool contains(Point x) const {
    for (int i = 0; i < n; i++)
      if (v[i] == x)
        return true;
    return false;
  }
  auto operator<=>(const Residual &) const = default;
};
// Every reachable target already uses at least three stones. Indexing
// copies by each sorted triple finds all of them, including repeated hits.
vector<Residual> residuals(const Shape &a) {
  vector<Residual> out;
  for (int i = 0; i < int(a.size()); i++)
    for (int j = i + 1; j < int(a.size()); j++)
      for (int k = j + 1; k < int(a.size()); k++) {
        auto it = by_triple.find(triple_code(a[j] - a[i], a[k] - a[i]));
        if (it == by_triple.end())
          continue;
        for (const Copy &e : it->second) {
          Residual q;
          for (auto u : e) {
            int x = a[i] + u;
            if (!binary_search(a.begin(), a.end(), x))
              q.v[q.n++] = x;
          }
          out.push_back(q);
        }
      }
  sort(out.begin(), out.end());
  out.erase(unique(out.begin(), out.end()), out.end());
  return out;
}
// Returns a subfamily with empty intersection, or an empty vector for failure.
bool certificate(const vector<Residual> &t, int blocker, vector<Point> *support) {
  const Residual *first = nullptr;
  for (auto &v : t)
    if (!v.contains(blocker)) {
      first = &v;
      break;
    }
  if (!first)
    return false;
  if (support)
    support->insert(support->end(), first->v.begin(), first->v.begin() + first->n);
  for (int j = 0; j < first->n; j++) {
    const Residual *w = nullptr;
    for (auto &v : t)
      if (!v.contains(blocker) && !v.contains(first->v[j])) {
        w = &v;
        break;
      }
    if (!w)
      return false;
    if (support)
      support->insert(support->end(), w->v.begin(), w->v.begin() + w->n);
  }
  return true;
}
// For each proposed first Maker placement, retain the singleton and
// intersecting-pair tactics. A small empty-intersection certificate bounds
// the initial Breaker replies that could spoil this placement.
bool wins3_edges(const vector<Residual> &all_edges, const Shape &blocks) {
  vector<Residual> edges;
  for (const auto &e : all_edges) {
    bool hit = false;
    for (int b : blocks)
      hit |= e.contains(b);
    if (!hit)
      edges.push_back(e);
  }
  Shape possible;
  for (auto &e : edges) {
    if (!e.n)
      return true;
    possible.insert(possible.end(), e.v.begin(), e.v.begin() + e.n);
  }
  sort(possible.begin(), possible.end());
  possible.erase(unique(possible.begin(), possible.end()), possible.end());
  Shape failures;
  bool first = true;
  for (auto x : possible) {
    vector<Residual> pairs, tactics;
    for (auto &e : edges) {
      Residual q;
      for (int j = 0; j < e.n; j++)
        if (e.v[j] != x)
          q.v[q.n++] = e.v[j];
      if (q.n < 2)
        tactics.push_back(q);
      if (q.n == 2)
        pairs.push_back(q);
    }
    sort(pairs.begin(), pairs.end());
    pairs.erase(unique(pairs.begin(), pairs.end()), pairs.end());
    for (size_t i = 0; i < pairs.size(); i++)
      for (size_t j = 0; j < i; j++) {
        Residual q = pairs[i];
        int meet = 0;
        for (int h = 0; h < 2; h++)
          if (q.contains(pairs[j].v[h]))
            meet++;
        if (meet == 1) {
          for (int h = 0; h < 2; h++)
            if (!q.contains(pairs[j].v[h]))
              q.v[q.n++] = pairs[j].v[h];
          tactics.push_back(q);
        }
      }
    Shape witness;
    if (!certificate(tactics, unused, &witness))
      continue;
    Shape test = first ? witness : failures;
    test.push_back(x);
    Shape bad;
    for (auto b : test) {
      if (!first && !has(failures, b))
        continue;
      if ((b == x || !certificate(tactics, b, nullptr)) && !has(bad, b))
        bad.push_back(b);
    }
    first = false;
    failures = std::move(bad);
    if (failures.empty())
      return true;
  }
  return false;
}

bool wins3(const Shape &a) {
  return wins3_edges(residuals(a), {});
}

int three_run(int argc, char **argv) {
  init();
  auto roots = seeds();
  sort(roots.begin(), roots.end(), [](auto &a, auto &b) {
    if (a.size() != b.size())
      return a.size() < b.size();
    return a < b;
  });
  int begin = argc > 1 ? atoi(argv[1]) : 0, end = argc > 2 ? atoi(argv[2]) : roots.size();
  if (begin < 0 || begin > end || end > int(roots.size()))
    return 2;
  unordered_set<Key, Hash> tested;
  set<Key> minimal;
  auto add_test = [&](const Shape &p) {
    Shape a = canonical(p);
    auto k = key(a);
    if (!tested.insert(k).second)
      return;
    if (wins3(a)) {
      for (size_t i = 0; i < a.size(); i++) {
        auto b = a;
        b.erase(b.begin() + i);
        if (wins3(b))
          return;
      }
      minimal.insert(k);
    }
  };
  if (begin == 0)
    add_test(base);
  // Seed intervals are deterministic. With an extra argument emit the
  // canonical minimal shapes for union across independently resumed intervals.
  for (int z = begin; z < end; z++) {
    const auto &f = roots[z];
    int s = 7 - f.size();
    set<int> near;
    for (auto &e : touching(f)) {
      int meet = 0;
      for (auto x : e)
        meet += has(f, x);
      if (meet >= max(1, 3 - s))
        near.insert(e.begin(), e.end());
    }
    auto add_extensions = [&](const Shape &inside, int n) {
      subsets(inside, n, [&](const Shape &extra) {
        Shape p = f;
        p.insert(p.end(), extra.begin(), extra.end());
        add_test(p);
      });
    };
    Shape nearall(near.begin(), near.end());
    for (auto x : f)
      near.erase(x);
    Shape local(near.begin(), near.end());
    for (int i = 0; i <= s; i++)
      add_extensions(local, i);
    if (s == 3)
      for (auto &e : touching(nearall)) {
        Shape outside;
        bool reaches = false;
        for (auto x : e)
          if (!has(f, x)) {
            outside.push_back(x);
            reaches |= !near.contains(x);
          }
        if (reaches)
          add_extensions(outside, 3);
      }
  }
  map<int, int> counts, wins;
  for (auto &k : tested)
    counts[size_key(k)]++;
  for (auto &k : minimal)
    wins[size_key(k)]++;
  cout << "range " << begin << " " << end << " of " << roots.size() << "\n";
  for (auto [k, v] : counts)
    cout << "candidates " << k << " " << v << "\n";
  for (auto [k, v] : wins)
    cout << "minimal " << k << " " << v << "\n";
  if (begin == 0 && end == int(roots.size())) {
    assert((wins == map<int, int>{{4, 2}, {5, 28}, {6, 297}, {7, 3614}}));
  }
  if (argc > 3)
    for (auto &k : minimal) {
      cout << "W";
      for (int i = 0; i < size_key(k); i++)
        cout << " " << k[i];
      cout << "\n";
    }
  return 0;
}

using Lookup = unordered_map<Key, Shape, Hash>;
struct Index {
  Lookup toward;
  unordered_set<Key, Hash> full;
};
Key relative_key(const Shape &p) {
  Key k;
  k.fill(unused);
  for (int i = 0; i < int(p.size()); i++)
    k[i] = p[i] - p[0];
  return k;
}
// Record the possible added cell for every oriented one-cell deletion.
// The complete subset index covers positions which already contain a core.
Index index_cores(const set<Shape> &cores) {
  Index idx;
  for (const auto &shape : cores)
    for (int d = 0; d < 8; d++) {
      Shape s;
      for (int x : shape)
        s.push_back(transform(x, d));
      sort(s.begin(), s.end());
      idx.full.insert(relative_key(s));
      for (int i = 0; i < int(s.size()); i++) {
        Shape k = s;
        int x = k[i];
        k.erase(k.begin() + i);
        auto &v = idx.toward[relative_key(k)];
        if (!has(v, x - k[0]))
          v.push_back(x - k[0]);
      }
    }
  return idx;
}
set<Point> live_sites(const Shape &a, int need) {
  set<Point> out;
  for (auto &e : touching(a)) {
    int count = 0;
    for (int x : e)
      count += has(a, x);
    if (count >= need)
      for (int x : e)
        if (!has(a, x))
          out.insert(x);
  }
  return out;
}
Shape move_sites(const Shape &a, const Index &idx, int need, int minimum_shadow = 3) {
  Shape out;
  for (unsigned mask = 1; mask < (1u << a.size()); mask++) {
    if (popcount(mask) < minimum_shadow)
      continue;
    Key k;
    k.fill(unused);
    int shift = a[countr_zero(mask)], j = 0;
    for (unsigned z = mask; z; z &= z - 1)
      k[j++] = a[countr_zero(z)] - shift;
    if (idx.full.contains(k)) {
      auto live = live_sites(a, need);
      return {live.begin(), live.end()};
    }
    auto it = idx.toward.find(k);
    if (it != idx.toward.end())
      for (auto x : it->second)
        if (!has(a, x + shift) && !has(out, x + shift))
          out.push_back(x + shift);
  }
  return out;
}
bool completed(const Shape &a) {
  for (auto &e : residuals(a))
    if (e.n == 0)
      return true;
  return false;
}
// Each candidate move reaches an optimistically winning three-turn core.
// Intersect the first Breaker replies which defeat each actual continuation.
bool wins4(const Shape &a, const Index &next) {
  if (completed(a))
    return true;
  auto X = move_sites(a, next, 2);
  if (X.size() < 2)
    return false;
  bool first = true;
  Shape failures;
  for (int x : X) {
    auto q = a;
    q.push_back(x);
    sort(q.begin(), q.end());
    auto E = residuals(q);
    Shape checks = failures;
    if (first) {
      checks = {x};
      for (auto &e : E)
        for (int i = 0; i < e.n; i++)
          if (!has(checks, e.v[i]))
            checks.push_back(e.v[i]);
    }
    Shape bad;
    for (int b : checks)
      if (b == x || !wins3_edges(E, {b}))
        bad.push_back(b);
    first = false;
    failures = std::move(bad);
    if (failures.empty())
      return true;
  }
  return false;
}
bool connected8(const Shape &a) {
  unsigned seen = 1;
  while (1) {
    unsigned old = seen;
    for (int i = 0; i < int(a.size()); i++)
      if (seen & (1u << i))
        for (int j = 0; j < int(a.size()); j++)
          if (abs(row(a[i]) - row(a[j])) <= 8 && abs(col(a[i]) - col(a[j])) <= 8)
            seen |= 1u << j;
    if (old == seen)
      return popcount(seen) == int(a.size());
  }
}
set<Shape> loadcores(const char *path) {
  ifstream f(path);
  if (!f)
    exit(2);
  set<Shape> w;
  string line;
  while (getline(f, line))
    if (line.starts_with("W ")) {
      istringstream s(line.substr(2));
      Shape a;
      int x;
      while (s >> x)
        a.push_back(x);
      assert(canonical(a) == a);
      w.insert(a);
    }
  return w;
}

// A distance-eight edge is compatible with disjoint live target supports.
// These are every in-range placement of two four-turn urgent triples.
template <typename Test> void nearby_urgent_triples(const set<Shape> &three, Test test) {
  set<Shape> triples, oriented;
  for (const auto &q : three)
    if (q.size() == 4)
      subsets(q, 3, [&](const Shape &p) { triples.insert(canonical(p)); });
  assert(triples.size() == 4);
  for (const auto &q : triples)
    for (int symmetry = 0; symmetry < 8; ++symmetry) {
      Shape copy;
      for (int x : q) copy.push_back(transform(x, symmetry));
      align(copy);
      oriented.insert(copy);
    }
  for (const auto &first : triples)
    for (const auto &second : oriented) {
      set<int> shifts;
      for (int x : first)
        for (int y : second)
          for (int i = -8; i <= 8; ++i)
            for (int j = -8; j <= 8; ++j)
              shifts.insert(x - y + i * stride + j);
      for (int shift : shifts) {
        Shape p = first;
        for (int y : second)
          if (!has(p, y + shift)) p.push_back(y + shift);
        if (p.size() == 6) test(p);
      }
    }
}

int four_run(int argc, char **argv) {
  init();
  if (argc < 2)
    return 2;
  auto w = loadcores(argv[1]);
  map<int, int> input_sizes;
  for (const auto &core : w)
    ++input_sizes[core.size()];
  if (input_sizes != map<int, int>{{4, 2}, {5, 28}, {6, 297}, {7, 3614}})
    throw runtime_error("supply the full three-turn catalogue, with emit");
  auto next = index_cores(w);
  set<Shape> ss;
  for (auto &q : w)
    for (int i = 0; i < int(q.size()); i++) {
      Shape k = q;
      k.erase(k.begin() + i);
      ss.insert(canonical(k));
    }
  vector<Shape> roots(ss.begin(), ss.end());
  sort(roots.begin(), roots.end(),
       [](auto &a, auto &b) { return a.size() != b.size() ? a.size() < b.size() : a < b; });
  int a = argc > 2 ? atoi(argv[2]) : 0, b = argc > 3 ? atoi(argv[3]) : roots.size();
  if (a < 0 || a > b || b > int(roots.size()))
    return 2;
  unordered_set<Key, Hash> tested;
  set<Key> minimal;
  auto test = [&](Shape input) {
    if (!connected8(input))
      return;
    auto p = canonical(input);
    auto pk = key(p);
    if (!tested.insert(pk).second)
      return;
    if (!wins4(p, next))
      return;
    for (int i = 0; i < int(p.size()); i++) {
      auto t = p;
      t.erase(t.begin() + i);
      if (wins4(t, next))
        return;
    }
    minimal.insert(pk);
  };
  if (a == 0) {
    nearby_urgent_triples(w, test);
    assert(minimal.contains(key(Shape{0, 1, 2, 10, 11, 12})));
  }
  for (int n = a; n < b; n++) {
    Shape k = roots[n];
    int spare = 6 - k.size();
    set<int> near = live_sites(k, max(1, 2 - spare));
    Shape local(near.begin(), near.end());
    for (int j = 0; j <= spare; j++)
      subsets(local, j, [&](const Shape &q) {
        auto p = k;
        p.insert(p.end(), q.begin(), q.end());
        test(p);
      });
    // A nonlocal spare needs a second spare in a shared target. If any
    // such target touches the seed neighborhood it supplies the current
    // pair; the possible final spare lies near the seed or the pair.
    if (spare >= 2) {
      Shape full_near = local;
      full_near.insert(full_near.end(), k.begin(), k.end());
      set<array<int, 2>> pairs;
      for (auto &e : touching(full_near))
        for (int i = 0; i < 6; i++)
          for (int j = i + 1; j < 6; j++) {
            int x = e[i], y = e[j];
            if (has(k, x) || has(k, y))
              continue;
            // If both are local, the third may be a nonlocal point sharing a live copy with either.
            pairs.insert({x, y});
          }
      for (auto [x, y] : pairs) {
        Shape p = k;
        p.push_back(x);
        p.push_back(y);
        if (!near.contains(x) || !near.contains(y))
          test(p);
        if (spare == 3) {
          auto rest = live_sites({x, y}, 1);
          rest.insert(near.begin(), near.end());
          for (int z : rest)
            if (!has(p, z) && (!near.contains(x) || !near.contains(y) || !near.contains(z))) {
              p.push_back(z);
              test(p);
              p.pop_back();
            }
        }
      }
    }
  }
  map<int, int> count, wins;
  for (auto &k : tested)
    count[size_key(k)]++;
  for (auto &k : minimal)
    wins[size_key(k)]++;
  cout << "range " << a << " " << b << " of " << roots.size() << "\n";
  for (auto [j, v] : count)
    cout << "candidates " << j << " " << v << "\n";
  for (auto [j, v] : wins)
    cout << "minimal " << j << " " << v << "\n";
  if (a == 0 && b == int(roots.size()))
    assert((wins == map<int, int>{{4, 7}, {5, 152}, {6, 13145}}));
  if (argc > 4)
    for (auto &k : minimal) {
      cout << "W";
      for (int j = 0; j < size_key(k); j++)
        cout << " " << k[j];
      cout << "\n";
    }
  return 0;
}

// Enumerate connected horizontal inputs directly, independently of the four-turn
// geometric seed generator and its nearby-triple supplement.
int horizontal_four_run(int argc, char **argv) {
  if (argc != 3) return 2;
  init();
  const auto next = index_cores(loadcores(argv[1]));
  set<Shape> expected;
  for (const auto &core : loadcores(argv[2]))
    if (all_of(core.begin(), core.end(), [](int x) { return row(x) == 0; })) expected.insert(core);
  set<Shape> winners;
  map<int, int> tested;
  for (int n = 1; n <= 6; ++n) {
    Shape p = {0};
    auto visit = [&](auto &&self) -> void {
      if (int(p.size()) < n) {
        int end = p.back();
        for (int gap = 1; gap <= 8; ++gap) {
          p.push_back(end + gap);
          self(self);
          p.pop_back();
        }
        return;
      }
      if (canonical(p) != p) return;
      ++tested[n];
      for (const auto &w : winners) {
        if (w.size() >= p.size()) continue;
        for (int translation : p)
          if (all_of(w.begin(), w.end(), [&](int x) { return has(p, x + translation); }) ||
              all_of(w.begin(), w.end(), [&](int x) { return has(p, translation - x); })) return;
      }
      if (wins4(p, next)) winners.insert(p);
    };
    visit(visit);
  }
  if (winners != expected) throw runtime_error("direct line census differs from four-turn catalogue");
  for (const auto &[n, total] : tested) cout << "connected horizontal " << n << " " << total << "\n";
  cout << "minimal horizontal sets " << winners.size() << "\n";
  return 0;
}

#include "snaky_ten_marked.hpp"
#include "snaky_ten_opening.hpp"

int main(int argc, char **argv) {
  if (argc > 1 && std::string(argv[1]) == "--opening")
    return snaky_opening::opening_run(argc - 1, argv + 1);
  if (argc > 1 && std::string(argv[1]) == "--line-four")
    return horizontal_four_run(argc - 1, argv + 1);
  if (argc > 1 && std::string(argv[1]) == "--five")
    return snaky_marked::five_run(argc - 1, argv + 1);
  if (argc > 1 && std::string(argv[1]) == "--four")
    return four_run(argc - 1, argv + 1);
  return three_run(argc, argv);
}
