# The first chart-repair shells are exactly paths, disjoint edges, and pentagons

Use [Gauss's exact grid-chart defect](https://github.com/eliottcassidy2000/math/blob/35fb7b48d4e3725929749aa25064d74bced06036/research/gauss-moore57-exact-two-chart-gap-and-edge-exchanges.md). In a hypothetical degree-57 Moore graph, delete a rooted edge and its two shores. Its 56×56 grid adjacency H recovers the actual two axis charts. An unlabelled competing partition consists of 56 blocks of 56 sites. Call a block defective if it is not an actual row or column. For exactly s defective blocks, 2≤s≤5, the minimum energy and the number of minimizers on a fixed grid are

| s | Exact minimum | Minimizing local move | Count over both axes |
|---|---:|---|---:|
| 2 | 216 | Swap the endpoints of an edge | 172,480 |
| 3 | 326 | Rotate the three vertices of a two-edge path | 18,627,840 |
| 4 | 432 | Two edge swaps on four different original lines | 6,910,928,640 |
| 5 | 540 | Rotate a pentagon | 193,729,536 |

The counts are invariant under the choice of edge in a putative completion. They count charts, not labelled assignments of names to proposed blocks. The new feature is the **two-unit surcharge at s=3** and its disappearance at s=5: a triangle cannot certify a three-cycle of migrations, but a pentagon does certify a five-cycle. This is about exact chart repair, not an assertion that short cycles obstruct the Moore graph's existence.

## Exact local cost of a single migrant

The known energy is E(S)=2(D(S)+e(S)), with D counting pairs sharing neither actual row nor column and e the number of graph edges inside. A nonlinear 56-set contributes at least 108. Moreover if no actual line contains 55 of its sites, its energy is at least 212. Indeed if its maximum occupancy is 3≤k≤54, the dominant line together with the outsiders gives D≥(56−k)(k−1)≥106. If k≤2, at most 56 pairs can share a row or column.

For s≤5, all the perfect blocks belong to one axis, since an actual row and column meet. Call that axis rows. They use 56−s lines, so the defective blocks are contained in the remaining s rows. A defective block with 55 sites on a line has its majority on one of those rows, never on a column. If all defective blocks have 55-site majorities, those majorities use different rows. The whole partition is then specified by one designated outgoing site a_i per affected row and a derangement of those sites among the rows. No labelling ambiguity remains.

For a block retaining its original row except a_i, with incoming site b, the exact energy is
```
108 + 2·1_{b is not adjacent to a_i} + 2·1_{column(b)=column(a_i)}.
```
The D term is 54 unless the removed site was in b's column, in which case it is 55. The e term is 1 unless b's unique neighbor in the row was removed. Thus the energy for a deranged chart is the 108s floor plus two explicit sums over the directed migrations. The formula also splits the entire singleton two-defect shell: an adjacent swap costs 216, a nonadjacent different-column swap 220, and a same-column swap 224 (in row coordinates).

## Minima and exact counts

The exhibited candidate minima are within two units of 108s. Any block without a 55-site majority costs at least 104 extra by the previous bound, so cannot occur at a minimum.

- **Two.** A derangement is one swap. It is minimal precisely on a grid edge. The number of grid edges is E_H=56²·55/2=86,240. Either row or column orientation is possible, giving twice that number.
- **Three.** A derangement is a directed three-cycle. Zero surcharge would require a triangle, impossible. A two-edge path has its three vertices on distinct rows and distinct columns: the middle vertex has a unique neighbor on each other line of both axes. Rotating either way incurs exactly one nonedge penalty and no column penalty. Conversely a surcharge of two requires two of the migrations to be actual edges, so it is exactly such a path. There are 56²·binom(55,2) path centers with an unordered neighbor pair. Multiply by two orientations of the directed three-cycle and two axes.
- **Four.** Zero surcharge is possible using two disjoint edges on four different rows. A directed four-cycle is forbidden; every floor minimizer must be two swaps. The count for one axis is binom(E_H,2)−56·binom(56·55,2)+binom(56,2)². The first subtraction removes pairs sharing a row, and the last term restores the pairs counted twice (both edges between the same two rows). The expression is positive. Multiply by two axes.
- **Five.** A zero-surcharge derangement is a 5-cycle, because a 3+2 split would contribute a triangle. Every pentagon lies on five distinct rows and five distinct columns: two vertices at distance one cannot share an axis line, and distance two cannot share a line, because they would have both the middle vertex and their removed actual shore hub as common neighbors. Each pentagon works in two cyclic orientations and two axes.

For the last count, the row-constant and column-constant contrast spaces give −1 with total multiplicity 110, the constants give 55, and on double contrasts H²+H=56I from the rooted grid identity. Their dimension is 3025. Since total trace is zero, the multiplicities of 7 and −8 are 1617 and 1408. Every closed walk of length five is a pentagon: a repeated vertex would split it into a shorter odd closed walk, but there are no loops or triangles. Hence the number of pentagons is
```
[55^5 − 110 + 1617·7^5 + 1408·(−8)^5]/10 = 48,432,384.
```
The strict axis distinction follows from the many surviving perfect lines, so no chart in the table is counted twice across the two axes.

## Three archived moves used

- [Reciprocal matching trades](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/moore_square_trades_20261129/README.md): trade only the marked outgoing sites while keeping the ambient host fixed. Here this move is forced throughout the small minimum shells, rather than an assumed search rule.
- [Moore branch-erasure inverse](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/moore57_exact_branch_erasure_20261201/README.md): an intact panel identifies the missing-line frame. Here the perfect blocks identify the axis before counting repairs.
- [K4 disjoint switches and crossing interactions](https://github.com/eliottcassidy2000/math/blob/18498bd5d5c916583c1859bdf5507c3065fc1ac3/research/k4-toothpick-chan-pak-and-signed-partner-read.md): split two independent swaps from a single longer cyclic move. Here triangle and square exclusions force a path at three and two swaps at four.
