# Erdős #151: 116 free edges in the degree-nine no-touch case

**Theorem, with exact finite replay.** If a graph has at least 40 vertices, maximum degree nine, at most 116 edges in no triangle, and none of those free edges is incident to a degree-nine vertex, then it has a safe ten-set (one containing no ambient maximal clique of size at least two). This is the no-touch swap problem, not unrestricted Erdős #151.

We use the reductions of the [109 support atlas](https://github.com/eliottcassidy2000/math/commit/00be15a58767e864f19325a73fdbd63c9aa0846f) and the [114 forced-triangle atlas](https://github.com/eliottcassidy2000/math/commit/c3cd790fdf1b653d209543c19328c82ec716b942). In the nine-usable-parent row with seven simple mates, b=29, the three separate charges from the ordinary outsider W are subtracted as in the 109 proof: W is not used in any of the retained square variants. The [replay](../04-computation/erdos151_no_touch_116_diagonal_replay.js) checks the same 43 numerical ledger rows at cap 116. Every mixed chart and nine-parent chart except the following is again covered by the existing prices:
```
nine simple mates, nineteen supports, a K_(4,5) with one missing edge.
(b,h) among (29,48), (29,49), (30,49).
```
Here h is the number of crossing free edges in the original ledger. The twenty possible missing edges are equivalent by row and column permutations. The worst row has 116−48−19=49 available exterior blockers. There are exactly 48 squares, with one exchange variant per choice of simple mate among its four corners.

## The extra blocker cannot buy a missing diagonal

A diagonal blocker is an edge between two representatives of opposite supports, and blocks all four variants of its unique square. A mate blocker is an edge from a representative of a support to a simple mate attached to another parent in the square. Give each variant weight 1/4, so the total weight is 48. A mate in the five-vertex part contributes a blocker of price at most 3/4: fix the support and that parent and there are at most three ways to select the remaining vertex. A mate in the four-vertex part gives price at most 1, and at full price its four affected squares have the same row pair and a fixed column, with the other column ranging over the remaining four.

Suppose at most 49 legal exterior blockers spoil all variants. Let m be the number of squares without a diagonal blocker. There can be at most four blockers from mates in the five-vertex part, by the deficit of at least 1/4 in their individual prices. They must cover the 2m variants using those mates on the missing squares, so 2m≤12 and m≤6.

* If 1≤m≤4, the m missing squares use at least m+2 distinct parent vertices. For one square this is immediate; for two or three use at least five vertices, and four squares cannot fit in five vertices (the largest complete bipartite rectangle there is 2×3, with three squares). Each distinct parent requires at least one mate blocker with its own mate endpoint, but at most m+1 blockers remain after the 48−m covered squares get their diagonals. Contradiction.
* If m is 5 or 6, at least four five-side mate blockers are needed. All four must have price exactly 3/4, all other blockers price 1, and no two may block the same variant: their upper total is already exactly 48. Consequently the 2m variants using four-side mates must be partitioned into full-price packets of four, so m=6 and there are precisely three such packets. Each packet is a four-square star on one row pair, as above. Their underlying sets must cover each of the six missing squares twice. Distinct stars intersect in at most one square (zero when row pairs differ); three distinct stars cannot supply six double-covered squares. If two stars coincide, they already double-cover their four squares and the third cannot double-cover the two remaining squares. Contradiction.

Thus m=0 even with an additional blocker. This is stronger than the immediate equality argument at cap 115, where all 48 blockers must already select one diagonal each.

## Exact diagonal incompatibility

Select a diagonal blocker in every square and discard any other blocker. The graph on the nineteen representatives must be triangle-free, since these edges are free. Every representative already has two free contacts to its own parents and is not degree nine, so its exterior diagonal degree is at most six.

The [replay](../04-computation/erdos151_no_touch_116_diagonal_replay.js) finds no choice of 48 diagonals satisfying these two conditions. Its exact recursion chooses a square with the fewest current options, tries both allowed diagonals, and discards a diagonal only if adding it would give degree seven or create a triangle. A pair of representatives is a possible diagonal of only one square, so the add/remove step is exact. The replay checks 13,325 nonterminal search nodes, with no search cutoff. This verifies the same diagonal obstruction independently of the cap-115 replay, and the preceding counting proof shows that it still applies at cap 116.

The [variant-weight certificate](https://github.com/eliottcassidy2000/math/commit/c761faeb2b61599f6749d1f63854b6ec5236f29e) distinguishes a square from a named mate choice. The [overlap-priced atlas](https://github.com/eliottcassidy2000/each-problem/commit/14782e82714d2f600613ec44ba2a7be05c202a61) motivates retaining which choices a blocker can hit simultaneously. The [trimer boundary counterexample](https://github.com/eliottcassidy2000/math/commit/2402fabd5c222df036a48c1f3eea0f89a5d6cce7) is another example where equality of a scalar cover price does not supply a disjoint geometric cover.
