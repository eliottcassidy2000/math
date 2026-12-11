// Reuse the native marked minimax only on the one straight three-stone core.
#include <bitset>
#define main check_snaky_ten_main
#include "check_snaky_ten.cpp"
#undef main

int maximum_diameter_20(const set<Shape>& catalogue, int size) {
  int result = 0;
  for (const Shape& shape : catalogue) {
    if (int(shape.size()) != size)
      continue;
    for (auto x : shape)
      for (auto y : shape) {
        int dr = abs(row(x)-row(y)), dc = abs(col(x)-col(y));
        result = max({result,5*max(dr,dc),4*(dr+dc)});
      }
  }
  return result;
}

int main(int argc, char** argv) {
  if (argc != 5)
    return 2;
  using namespace snaky_opening;
  init();
  init_support_differences();
  top_t = 7;
  for (int t = 3; t <= 6; ++t)
    set_deck(t, loadcores(argv[t-2]));
  assert(decks[3].cores.size() == 3941 && decks[4].cores.size() == 13304);
  assert(decks[5].cores.size() == 715 && decks[6].cores.size() == 160);
  assert(maximum_diameter_20(decks[5].cores,4) == 24);
  assert(maximum_diameter_20(decks[5].cores,5) == 48);
  assert(maximum_diameter_20(decks[6].cores,4) == 28);
  set<int> window;
  for (int r = -5; r <= 5; ++r)
    for (int c = -5; c <= 5; ++c)
      assert(support_differences.contains(r*stride+c));
  for (int v : support_differences)
    for (int dr = -3; dr <= 3; ++dr)
      for (int dc = -3; dc <= 3; ++dc)
        window.insert(v+dr*stride+dc);
  assert(window.size() == 421);
  for (int t : {5,6})
    for (const Shape& shape : decks[t].cores)
      for (int x : shape)
        for (int y : shape)
          assert(window.contains(x-y));
  for (const Shape& shape : decks[4].cores)
    if (shape.size() <= 5)
      for (int x : shape)
        for (int y : shape)
          assert(support_differences.contains(x-y));
  set<int> sums{0};
  for (int i = 0; i < 5; ++i) {
    set<int> next;
    for (int u : sums)
      for (int v : window)
        next.insert(u+v);
    sums.swap(next);
  }
  assert(sums.size() == 10341);
  assert(count_if(sums.begin(),sums.end(),[](int x) {
    return row(x) >= col(x) && col(x) >= 0 && x != 0;
  }) == 1340);
  constexpr int center=160, extent=321;  // The largest coordinate in 39N is 156.
  array<bitset<extent>,extent> rows{};
  rows[center].set(center);
  set<int> neighborhood;
  for (const auto& shape : offsets)
    neighborhood.insert(shape.begin(),shape.end());
  for (int i=1;i<=39;++i) {
    array<bitset<extent>,extent> next{};
    for (int j=0;j<extent;++j) {
      if (rows[j].none())
        continue;
      for (int v : neighborhood) {
        int c=col(v),r=j+row(v);
        next[r] |= c>=0 ? rows[j]<<c : rows[j]>>(-c);
      }
    }
    rows=next;
    if (i != 8 && i != 39)
      continue;
    int sites=0, types=0;
    for (int j=0;j<extent;++j) {
      sites+=rows[j].count();
      for (int c=center;c<=j;++c)
        types+=rows[j][c];
    }
    if (i == 8)
      assert(sites==2897 && types-1==388);
    else
      assert(sites==69733 && types-1==8842);
  }
  cout << "388 possible second Maker displacement types; 8842 first Breaker mark types\n";

  Shape core{0,1,2}, dead;
  for (int r = 0; r <= 12; ++r) {
    for (int c = -12; c <= 1; ++c) {
      int x = r*stride+c;
      if (has(core,x) || solve(core,6,{x}))
        continue;
      for (int rr : {r,-r})
        for (int cc : {c,2-c})
          dead.push_back(rr*stride+cc);
    }
  }
  sort(dead.begin(),dead.end());
  dead.erase(unique(dead.begin(),dead.end()),dead.end());
  assert(dead.size() == 24);
  cout << "single prior blockers killing the straight triple:";
  for (int x : dead) {
    int r = abs(row(x)), c = col(x);
    assert((r == 3 && c == 1) || (r >= 1 && r <= 2 && c >= -1 && c <= 3)
           || (!r && (c == -1 || c == 3)));
    cout << " (" << row(x) << "," << col(x) << ")";
  }
  cout << "\n";
  for (int length : {1,2}) {
    Shape stops;
    for (int r = -14; r <= 14; ++r) {
      for (int c = -14; c <= length+14; ++c) {
        int b = r*stride+c;
        if (b == 0 || b == length)
          continue;
        bool wins = false;
        if (length == 1)
          wins = (b != -1 && !has(dead,b+1)) || (b != 2 && !has(dead,b));
        else
          wins = b != 1 && !has(dead,b);
        if (!wins)
          stops.push_back(b);
      }
    }
    cout << "single blockers of axial pair distance " << length << ":";
    assert(stops.size() == (length == 1 ? 18 : 25));
    for (int b : stops)
      cout << " (" << row(b) << "," << col(b) << ")";
    cout << "\n";
  }

  // For farther spares the published radius-eleven singleton lemma applies.
  set<pair<int,int>> rescue;
  int tested = 0;
  for (int r = 0; r <= 11; ++r)
    for (int c = -11; c <= 13; ++c) {
      int x = r*stride+c;
      if (has(core,x) || x == -1)
        continue;
      Shape four = core;
      four.push_back(x);
      sort(four.begin(),four.end());
      if (detachable_fourth(four) != unused)
        continue;
      ++tested;
      if (solve(four,6,{-1}))
        rescue.emplace(r,c);
    }
  const set<pair<int,int>> expected = {
      {0,3},{1,0},{1,2},{1,3},{1,4},{2,1},{2,2},{2,3}};
  assert(tested == 188 && rescue == expected);
  cout << "straight triple with exterior block: 15 actual single-stone rescues; "
          "188 nonredundant half-plane positions checked\n";
}
