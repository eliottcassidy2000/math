# Exact adaptive two-lie budgets for all odd rectangles below 128 cells

Every odd-by-odd rectangle with sides at least three and fewer than 128 cells needs exactly

    ceil(3mn/2) + 2

adaptive one-observer quartet reads to recover the cross-cut up to complement when two replies may be wrong. The smallest case is **16 on 3×3**; further examples are **25 on 3×5, 55 on 5×7, and 76 on 7×7**. This extends [Euclid's exact 5×5 certificate](https://github.com/eliottcassidy2000/math/commit/efdf16f5a333b205c4c9dba1d601c3b675d53e7a) and closes 40 more odd shapes up to transposition. This is a finite certified range, not a theorem for all odd rectangles.

## One omission pattern works across the range

Index cells row-major from zero. Begin with the [odd row-splice bank](https://github.com/eliottcassidy2000/math/commit/568e210c4bbb31c09fb1e572e6153eb9c3622156): cycle each of the first m−1 rows; alternate the two cycle matchings in the first n−1 columns and use the antipodal matching in the last column. In every column subdivide its last enumerated vertical edge by the new row cell. In the last row add the edge cover in step-two order, starting at column zero. This is a bank of L=ceil(3mn/2) comparisons.

For every shape other than 3×3, omit the original row-zero edge (0,1), and the edge in column c=n−4 between rows m−2 and m−1. For 3×3 omit (6,8) and (8,7) instead. Then all tested boards can be decoded with at most four adaptive queries after the initial L−2. The same parameter rule reproduces the 36-query initial bank in the 5×5 result.

## Smaller complete certificate via spanning-tree cuts

On an initial transcript, consider all candidates with at most two discrepancies; keep the remaining lie budget for each. By XOR translation it suffices to test true assignment all zero and every initial error pattern of weight at most two. A rival differs from zero by a cut of size at most four. We enumerate these cuts without deleting four probe edges and running a separate graph search after each deletion.

Fix a spanning tree of the initial bank. For every tree edge, store the shore away from a fixed root and its full-bank cut mask. Over F₂ the tree-edge cut coordinates are independent: selecting a set of crossing tree edges specifies the vertex labels uniquely up to complement. A cut of size at most four crosses at most four tree edges, so enumerate subsets of at most four tree edges, XOR both masks, and retain precisely the full-bank cuts of weight at most four. No candidate can be missed, and none occurs twice. For example at 5×7 this uses 52,956 tree subsets instead of 249,900 four-edge deletions. The solver next tries every legal row/column query on each state, recursively charging the incompatible candidates one lie and requiring success for both replies. Queries with identical or complementary candidate splits need only be tried once. Memoization modulo shared XOR translation changes no answer. All **304,148 initial error patterns** across the 41 shapes pass.

**Lower bound.** On every truthful branch, each point has degree at least three in the queried multigraph; otherwise two lies can hide its singleton flip. Hence at least L queries are needed. Suppose a strategy could always finish in L+1. Roll back any truthful query after L: if its endpoint had degree three before its removal, reversing this reply would make the original and that endpoint's flip both viable with no way to distinguish them within the remaining budget. Thus the degree-three minimum must already hold at L. At L its degree sequence has exactly one point of degree four, so the L-th query touches a point of degree three. Reverse that reply. The original is still viable with one lie left, and the degree-three singleton flip is viable with no lies left. It can supply the final truthful answer and the original can match it. This rules out the L+1 cap, including for 3×3, by the same rollback argument as the older odd bound.

## Verified range

| Smaller side | Larger odd side(s) |
|---|---|
| 3 | 3 through 41 |
| 5 | 5 through 25 |
| 7 | 7 through 17 |
| 9 | 9 through 13 |
| 11 | 11 |

The [C++20 verifier](nemenyi_odd_rook_two_lie_spanning_tree_cut_verifier_20261212.cpp) takes the two sides. To reproduce the full range, compile with `g++ -O3 -std=c++20`, then do:

```sh
for m in 3 5 7 9 11; do
  for ((n=m;n*m<128;n+=2)); do ./oddtrees "$m" "$n" || exit 1; done
done
```

The use of this warm omission pattern suggests a uniform theorem, but the unresolved step is a parameter-independent description of all the small cuts and viable transcripts.
