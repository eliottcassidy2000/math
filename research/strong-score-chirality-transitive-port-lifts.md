# A strong transitive-port lift of the seven-site score chirality barrier

**FINITE-EXACT:** The two seven-site Hamilton maxima in the named score fiber (1,2,3,3,4,4,4) extend to disconnected maxima in the full named score-polytope edge graph at orders 8, 9 and 10. The exact saddle losses are 4 and 8 at orders 8 and 9; at order 10 the loss is between 11 and 16. **PROVED for all sizes:** the lifted scores force strength on every realization, and the original commuting square lifts with both saddle vertices exactly 2^(r+1) below its corners after adjoining r vertices. The claim that other paths cannot bypass the square remains finite, not an all-order barrier.

## Literal construction and score cuts

Decode a founder mask on the seven names 0,…,6 with bits in lexicographic pair order (i,j), i<j, bit one for i→j. Take corners 1444360 and 592904, and intermediates 657928 and 1379336. Let U={4,5,6}, L={0,1,2,3}. Adjoin r new sites in a transitive block P, with U→P→L. The score list in increasing order is (1,2,3,3,4,5,…,r+3,r+4,r+4,r+4). The gap between each prefix score sum and the minimum binomial(prefix size,2) is 1,2,3, then 3 through the first high vertex, then 2, then 0. No proper prefix can give a tight cut, so every tournament with these named scores is strong. More precisely exactly three arcs exit L into its complement, and every prefix consisting of L and the first few ascending-score pad sites has exactly three outgoing arcs. This last statement holds on the entire fiber, even when pad contacts are no longer uniform.

## The marked square at every order

For a permutation of the old seven sites, the possible insertion slots for a nonempty pad segment are: before its first vertex when that vertex lies in L; after its last when it lies in U; and between consecutive U,L vertices. An old missing forward edge requires insertion in its slot; if that slot is unavailable, discard the permutation. Choose any subset of the other slots. With j chosen slots including all mandatory ones, assigning the r new labeled vertices surjectively to the j slots gives exactly j! S(r,j) paths (S is a Stirling number of the second kind). The order inside any part is forced by P.

Accumulating the per-permutation slot subsets gives these coefficient rows in j=0,…,4:
```
corners       117 361 388 168 24
intermediates 115 357 386 168 24
```
For example, for a permissible permutation with b mandatory and u possible slots, add binomial(u−b,j−b) to the coefficient of j! S(r,j). The difference is 2 at r=0 and 4+4 S(r,2)=2^(r+1) for r≥1. The same two directed cycles can still be reversed in either order, since their arcs lie in the old seven names. This proves an upper bound on the loss necessary to connect the corners in the full score fiber, not a lower bound outside the verified orders.

## Full finite fibers

| Order | Labeled score-fiber size | Max H | Components at maximum | Minimum loss between corners |
| ---: | ---: | ---: | --- | --- |
| 8 | 2,348 | 361 | 6+6 | 4 |
| 9 | 12,608 | 1,137 | 6+6 | 8 |
| 10 | 67,656 | 3,697 | 6+6 | 11–16 |

At orders 8 and 9 the next distinct height is 357 and 1,129 respectively, and the commuting square connects the corners there. The corresponding superlevel has 24 boards and is connected. At order 10 there are no new boards through height 3,687; the square connects at 3,681. The intermediate superlevels were not checked.

Enumeration recipe: keep residual outdegrees d[v]. On eliminating the least remaining vertex i, enumerate subsets S of later vertices of size d[i], orient i→S and all complementary arcs into i, subtract one from d[j] for each such incoming neighbor j, and discard if any remaining d[j] is outside [0,remaining size−1]. Restore the residuals and iterate. Each labeled tournament has exactly one such record. Count directed Hamilton paths with D({i},i)=1 and D(S∪{j},j)+=D(S,i) for i→j and j outside S. For the superlevel graph connect A,B exactly when the directed arcs in A but not B form a single directed cycle (the [score-polytope edge test](https://github.com/eliottcassidy2000/each-problem/commit/614a8d7dbc992d1843ff979a7629b7e5dc9bdb8a)). Connectivity is undirected. This includes cycles of every length, not just triangles.

## Archive lenses

- [Triangle-spine slot transfer](https://github.com/eliottcassidy2000/math/blob/0226d886d2f44895c38e350132e3974814a46468/research/gauss-cycle-041-chan-pak-triangle-spine-transfer-subpower-spectrum.md): the slot basis survives transitive insertions, but here labels make some slots mandatory.
- [Rooted carousel prefix balance](https://github.com/eliottcassidy2000/each-problem/commit/aa942da975c863e06db10e51b6e30e4f78238be0): retains the literal number of cross-cut defects; here the load is three throughout the whole middle bank.
- [Early Hamilton landscape phase transition](https://github.com/eliottcassidy2000/math/commit/c5307d7b8b54869caf34a73bc7d4f207d97169e4): separates a height barrier from ordinary adjacency. Here the move set is much larger and the score vector is fixed throughout; the two corners differ only by named chirality.
