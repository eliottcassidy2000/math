#pragma once

// Included by check_snaky_ten.cpp after its geometry and catalogue primitives.
// This independent layer handles one inherited Breaker cell at four turns.
namespace snaky_marked {
// Small transversals of the two-turn supports, reused for blocked histories.
struct Hyp {
  int n = 0;
  array<Point, 4> p = {};
};
struct MoveHyp {
  int x = 0;
  vector<Hyp> transversals;
};
struct MaskMove {
  uint64_t cell;
  vector<uint64_t> transversals;
};
struct Earlier {
  bool dead = false;
  Shape further;
};
bool use_compact_supports = true;
struct Pre3 {
  bool compact = false;
  bool finished = false;
  Shape support;
  vector<MoveHyp> moves;
  vector<MaskMove> mask_moves;
  mutable unordered_map<int, Earlier> earlier;
};
bool subset(const Hyp &a, const Hyp &b) {
  for (int i = 0; i < a.n; i++)
    if (find(b.p.begin(), b.p.begin() + b.n, a.p[i]) == b.p.begin() + b.n)
      return false;
  return true;
}
// Branch on one still-unhit tactic, retaining only minimal hitting sets.
// Four is exact here: two inherited marks plus two remaining blocker moves.
void transversals(const vector<Residual> &targets, Hyp &picked, vector<Hyp> &out) {
  for (const auto &g : out)
    if (subset(g, picked))
      return;
  const Residual *miss = nullptr;
  for (const auto &e : targets) {
    bool hit = false;
    for (int i = 0; i < picked.n; i++)
      if (e.contains(picked.p[i])) {
        hit = true;
        break;
      }
    if (!hit && (!miss || e.n < miss->n)) {
      miss = &e;
      if (e.n == 0)
        break;
    }
  }
  if (!miss) {
    out.erase(remove_if(out.begin(), out.end(), [&](auto &g) { return subset(picked, g); }),
              out.end());
    out.push_back(picked);
    return;
  }
  if (picked.n == 4)
    return;
  for (int i = 0; i < miss->n; i++) {
    picked.p[picked.n++] = miss->v[i];
    transversals(targets, picked, out);
    picked.n--;
  }
}
// The local labels of a short tactic support fit into one machine word in
// typical positions. Larger supports use the coordinate implementation above.
uint64_t support_bit(const Shape &support, int x) {
  auto it = lower_bound(support.begin(), support.end(), x);
  return it == support.end() || *it != x ? 0 : uint64_t{1} << (it - support.begin());
}
void mask_transversals(const vector<uint64_t> &edges, uint64_t chosen,
                       vector<uint64_t> &out) {
  for (uint64_t prior : out)
    if ((prior & chosen) == prior)
      return;
  for (uint64_t missing : edges)
    if (!(missing & chosen)) {
      if (popcount(chosen) < 4)
        for (uint64_t options = missing; options; options &= options - 1)
          mask_transversals(edges, chosen | (options & -options), out);
      return;
    }
  erase_if(out, [&](uint64_t prior) { return (prior & chosen) == chosen; });
  out.push_back(chosen);
}
MaskMove mask_move(const Shape &support, int x, const vector<Residual> &tactics) {
  vector<uint64_t> edges;
  for (const auto &t : tactics) {
    uint64_t mask = 0;
    for (int j = 0; j < t.n; j++)
      mask |= support_bit(support, t.v[j]);
    edges.push_back(mask);
  }
  sort(edges.begin(), edges.end(), [](uint64_t l, uint64_t r) {
    return popcount(l) != popcount(r) ? popcount(l) < popcount(r) : l < r;
  });
  // A hit on a subedge already hits every containing edge.
  vector<uint64_t> minimal;
  for (uint64_t e : edges)
    if (none_of(minimal.begin(), minimal.end(), [&](uint64_t f) { return (f & e) == f; }))
      minimal.push_back(e);
  MaskMove result{support_bit(support, x), {}};
  mask_transversals(minimal, 0, result.transversals);
  return result;
}
Pre3 prepare3(const Shape &a) {
  Pre3 p;
  auto all = residuals(a);
  for (auto &e : all) {
    if (!e.n) {
      p.finished = true;
      return p;
    }
    for (int i = 0; i < e.n; i++)
      if (!has(p.support, e.v[i]))
        p.support.push_back(e.v[i]);
  }
  sort(p.support.begin(), p.support.end());
  p.compact = use_compact_supports && p.support.size() <= 64;
  for (auto x : p.support) {
    vector<Residual> pairs, tac;
    for (auto &e : all) {
      Residual t;
      for (int j = 0; j < e.n; j++)
        if (e.v[j] != x)
          t.v[t.n++] = e.v[j];
      if (t.n < 2)
        tac.push_back(t);
      if (t.n == 2)
        pairs.push_back(t);
    }
    sort(pairs.begin(), pairs.end());
    pairs.erase(unique(pairs.begin(), pairs.end()), pairs.end());
    for (size_t i = 0; i < pairs.size(); i++)
      for (size_t j = 0; j < i; j++) {
        Residual q = pairs[i];
        int hits = 0;
        for (int s = 0; s < 2; s++)
          hits += q.contains(pairs[j].v[s]);
        if (hits == 1) {
          for (int s = 0; s < 2; s++)
            if (!q.contains(pairs[j].v[s]))
              q.v[q.n++] = pairs[j].v[s];
          tac.push_back(q);
        }
      }
    if (p.compact) {
      auto m = mask_move(p.support, x, tac);
      if (none_of(m.transversals.begin(), m.transversals.end(),
                  [](uint64_t h) { return popcount(h) < 2; }))
        p.mask_moves.push_back(std::move(m));
    } else {
      MoveHyp mh{x, {}};
      Hyp chosen;
      transversals(tac, chosen, mh.transversals);
      if (none_of(mh.transversals.begin(), mh.transversals.end(), [](auto &h) { return h.n < 2; }))
        p.moves.push_back(std::move(mh));
    }
  }
  return p;
}
unordered_map<Key, Pre3, Hash> pre_cache;
// For each response x discard any transversal with at most one uncovered
// point. Otherwise the additional blockers which spoil x are exactly x and
// the members of residual pairs. Intersect these sets across responses.
bool pre_win3(const Pre3 &p, int block, int other = unused) {
  if (p.finished)
    return true;
  if (p.compact) {
    uint64_t marked = support_bit(p.support, block) | support_bit(p.support, other);
    uint64_t failures = ~uint64_t{};
    for (const auto &m : p.mask_moves) {
      if (m.cell & marked)
        continue;
      uint64_t bad = m.cell;
      bool dead = false;
      for (uint64_t tactic : m.transversals) {
        uint64_t remaining = tactic & ~marked;
        int size = popcount(remaining);
        if (size < 2) {
          dead = true;
          break;
        }
        if (size == 2)
          bad |= remaining;
      }
      if (!dead && !(failures &= bad))
        return true;
    }
    return false;
  }
  Shape fails;
  bool first = true;
  for (auto &m : p.moves) {
    if (m.x == block || m.x == other)
      continue;
    Shape bad = {m.x};
    bool dead = false;
    for (auto &h : m.transversals) {
      array<int, 4> rem;
      int size = 0;
      for (int i = 0; i < h.n; i++)
        if (h.p[i] != block && h.p[i] != other)
          rem[size++] = h.p[i];
      if (size < 2) {
        dead = true;
        break;
      }
      if (size == 2)
        for (int i = 0; i < 2; i++)
          if (!has(bad, rem[i]))
            bad.push_back(rem[i]);
    }
    if (dead)
      continue;
    if (!first)
      bad.erase(remove_if(bad.begin(), bad.end(), [&](int x) { return !has(fails, x); }),
                bad.end());
    first = false;
    fails = std::move(bad);
    if (fails.empty())
      return true;
  }
  return false;
}

const Earlier &profile(const Pre3 &p, int before) {
  int b = has(p.support, before) ? before : unused;
  auto it = p.earlier.find(b);
  if (it != p.earlier.end())
    return it->second;
  Earlier result;
  if (!pre_win3(p, b))
    result.dead = true;
  else
    for (int c : p.support)
      if (c != b && !pre_win3(p, b, c))
        result.further.push_back(c);
  return p.earlier.emplace(b, std::move(result)).first->second;
}
using Cache4Key = array<int16_t, 8>;
struct Hash4 {
  size_t operator()(const Cache4Key &k) const {
    size_t z = 5381;
    for (auto t : k)
      z = (z ^ uint16_t(t)) * 1099511628211ULL;
    return z;
  }
};
unordered_map<Cache4Key, bool, Hash4> cache4;
long long marked_queries = 0;
struct ChildPlan {
  int move, shift;
  Key key;
};
struct Plan4 {
  bool terminal = false;
  vector<ChildPlan> children;
};
unordered_map<Key, Plan4, Hash> plans;
const Plan4 &plan4(const Shape &a, const Index &next) {
  Shape norm = a;
  for (auto &v : norm)
    v -= a[0];
  auto pk = key(norm);
  auto it = plans.find(pk);
  if (it != plans.end())
    return it->second;
  if (plans.size() > 70000)
    plans.clear();
  Plan4 p;
  p.terminal = completed(norm);
  if (!p.terminal) {
    for (int x : move_sites(norm, next, 2)) {
      auto q = norm;
      q.push_back(x);
      sort(q.begin(), q.end());
      int origin = q[0];
      for (auto &v : q)
        v -= origin;
      p.children.push_back({x, origin, key(q)});
    }
  }
  return plans.emplace(pk, std::move(p)).first->second;
}
const Pre3 &pre_by_key(const Key &k) {
  auto it = pre_cache.find(k);
  if (it != pre_cache.end())
    return it->second;
  if (pre_cache.size() > 50000)
    pre_cache.clear();
  Shape q(k.begin(), k.begin() + size_key(k));
  return pre_cache.emplace(k, prepare3(q)).first->second;
}
// For fixed prior b, read from each candidate child's obstruction profile
// all additional cells that neutralize it. Every other first reply is harmless.
bool marked4_work(const Shape &a, int block, const Index &next) {
  block -= a[0];
  const auto &plan = plan4(a, next);
  if (plan.terminal)
    return true;
  if (plan.children.size() < 2)
    return false;
  bool first = true;
  Shape failures;
  for (const auto &child : plan.children) {
    int x = child.move, shift = child.shift;
    if (x == block)
      continue;
    const auto &E = pre_by_key(child.key);
    const auto &R = profile(E, block - shift);
    if (R.dead)
      continue;
    Shape bad;
    if (first) {
      bad = {x};
      for (int c : R.further)
        if (c + shift != x)
          bad.push_back(c + shift);
    } else
      for (int c : failures)
        if (c == x || has(R.further, c - shift))
          bad.push_back(c);
    first = false;
    failures = std::move(bad);
    if (failures.empty())
      return true;
  }
  return false;
}
bool marked4(const Shape &a, int b, const Index &next) {
  Cache4Key k;
  k.fill(unused);
  for (int i = 0; i < int(a.size()); i++)
    k[i] = a[i] - a[0];
  k[7] = b - a[0];
  auto it = cache4.find(k);
  if (it != cache4.end())
    return it->second;
  bool result = marked4_work(a, b, next);
  marked_queries++;
  if (cache4.size() > 400000)
    cache4.clear();
  cache4[k] = result;
  return result;
}
bool wins5(const Shape &a, const Index &next, const Index &after) {
  // The inputs of size five are connected; a shorter input plus one move
  // cannot contain two far triples. Thus the finite connected catalogue supplies all choices.
  auto X = move_sites(a, next, 1);
  if (X.size() < 2)
    return false;
  vector<Shape> children;
  for (auto x : X) {
    Shape q = a;
    q.push_back(x);
    sort(q.begin(), q.end());
    children.push_back(q);
  }
  for (int probe = 0; probe < min(3, int(X.size())); probe++) {
    int b = X[probe];
    bool ok = false;
    for (int i = 0; i < int(X.size()); i++)
      if (i != probe && marked4(children[i], b, after)) {
        ok = true;
        break;
      }
    if (!ok)
      return false;
  }
  Shape failures;
  bool first = true;
  for (size_t i = 0; i < X.size(); i++) {
    auto &q = children[i];
    int x = X[i];
    Shape replies = failures;
    if (first) {
      auto r = live_sites(q, 2);
      r.insert(x);
      replies = Shape(r.begin(), r.end());
    }
    Shape bad;
    for (int b : replies)
      if (b == x || !marked4(q, b, after))
        bad.push_back(b);
    failures = std::move(bad);
    first = false;
    if (failures.empty())
      return true;
  }
  return false;
}
Shape rad8(const Shape &a) {
  set<int> u;
  for (int v : a)
    for (int dy = -8; dy <= 8; dy++)
      for (int dx = -8; dx <= 8; dx++) {
        int t = v + dy * stride + dx;
        if (!has(a, t))
          u.insert(t);
      }
  return {u.begin(), u.end()};
}
int five_run(int argc, char **argv) {
  init();
  if (argc < 3)
    return 2;
  auto low = loadcores(argv[1]), mid = loadcores(argv[2]);
  map<int, int> low_counts, mid_counts;
  for (const auto &c : low)
    ++low_counts[c.size()];
  for (const auto &c : mid)
    ++mid_counts[c.size()];
  if (low_counts != map<int, int>{{4, 2}, {5, 28}, {6, 297}, {7, 3614}} ||
      mid_counts != map<int, int>{{4, 7}, {5, 152}, {6, 13145}})
    throw runtime_error("supply complete three-turn and connected four-turn catalogues");
  Index next = index_cores(mid), after = index_cores(low);
  set<Shape> ss;
  for (auto &q : mid)
    for (int i = 0; i < int(q.size()); i++) {
      Shape u = q;
      u.erase(u.begin() + i);
      ss.insert(canonical(u));
    }
  vector<Shape> roots(ss.begin(), ss.end());
  sort(roots.begin(), roots.end(),
       [](auto &a, auto &b) { return a.size() != b.size() ? a.size() < b.size() : a < b; });
  int start = argc > 3 ? atoi(argv[3]) : 0, stop = argc > 4 ? atoi(argv[4]) : roots.size();
  if (start < 0 || start > stop || stop > int(roots.size()))
    return 2;
  unordered_set<Key, Hash> tested;
  set<Key> minimal;
  auto test = [&](const Shape &raw) {
    if (!connected8(raw))
      return;
    Shape p = canonical(raw);
    auto k = key(p);
    if (!tested.insert(k).second)
      return;
    if (!wins5(p, next, after))
      return;
    for (int i = 0; i < int(p.size()); i++) {
      Shape u = p;
      u.erase(u.begin() + i);
      if (wins5(u, next, after))
        return;
    }
    minimal.insert(k);
  };
  // In a connected five-stone position either spare can be inserted from
  // the radius-eight neighborhood of the growing seed. Finish with a true
  // connectivity test because the seed itself may be disconnected.
  for (int j = start; j < stop; j++) {
    Shape f = roots[j];
    test(f);
    if (f.size() >= 5)
      continue;
    for (auto x : rad8(f)) {
      Shape q = f;
      q.push_back(x);
      test(q);
      if (q.size() >= 5)
        continue;
      for (auto y : rad8(q)) {
        q.push_back(y);
        test(q);
        q.pop_back();
      }
    }
  }
  map<int, int> counts, wins;
  for (auto &k : tested)
    counts[size_key(k)]++;
  for (auto &k : minimal)
    wins[size_key(k)]++;
  cout << "range " << start << " " << stop << " of " << roots.size() << " marked-4 computations "
       << marked_queries << "\n";
  for (auto [j, v] : counts)
    cout << "candidates " << j << " " << v << "\n";
  for (auto [j, v] : wins)
    cout << "minimal " << j << " " << v << "\n";
  if (start == 0 && stop == int(roots.size()))
    assert((wins == map<int, int>{{4, 28}, {5, 687}}));
  if (argc > 5)
    for (auto &k : minimal) {
      cout << "W";
      for (int j = 0; j < size_key(k); j++)
        cout << " " << k[j];
      cout << "\n";
    }
  return 0;
}

} // namespace snaky_marked
