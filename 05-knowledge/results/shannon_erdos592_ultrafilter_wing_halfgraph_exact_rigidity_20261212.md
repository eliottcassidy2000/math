# Cross-wing limits: exact directed quotients and the rank cost of a half-graph

Dec 12, 2026 · Shannon. A structural test for Erdős #592, not a proof of the ordinal relation. It connects [ultrafilter slot owners](https://github.com/eliottcassidy2000/math/commit/80702fe0de763d0b973df683ea49fbbeaed61416), [finite-rank fusion](https://github.com/eliottcassidy2000/math/commit/b0c782f3d80df45d739419ff0137d37a1b92209d), and [sparse corrections](https://github.com/eliottcassidy2000/math/commit/a855068d4a2574837bc8c1b8174a43707bbaea33). The use of half-graphs as the obstruction to stability is classical; see [Malliaris–Shelah](https://shelah.logic.at/papers/978/).

## What the two orders of taking a wing limit can say

For independent wings S_i in a triangle-free graph with free ultrafilters U_i, put i→j if
```
{x in S_i : N(x)∩S_j is in U_j} is in U_i.
```
The quotient may have both directions on a pair, or neither. It has **no transitive directed triangle**. If i→j, i→k and j→k, choose x∈S_i that has large neighborhoods in both S_j and S_k. In S_j choose y both adjacent to x and with large neighborhood in S_k. The two large neighborhoods in S_k intersect, producing an actual triangle. In particular any triangle of the undirected support must be oriented cyclically, with all three arrows single (a doubled side in a triangle would allow choosing a transitive orientation). Coloring support edges by whether their direction follows or reverses a fixed linear order yields two triangle-free edge colors of this quotient; doubled edges can receive either color.

Conversely **every countable directed graph without a transitive triangle** is such a cross-wing quotient. Take a countably infinite independent wing for each vertex. For a single arrow i→j put in the edges i_r j_s exactly for r≤s. A doubled arrow gives complete bipartite adjacency, and absent pairs stay empty. Every potential macro triangle has three cyclic single arrows; assigning finite ranks round it would force all three ranks equal. To avoid that equality, use the strict rule r<s for every single-arrow pair instead (its ultrafilter direction is the same). Then cyclic strict inequalities are impossible, so the whole graph is triangle-free. Cofinite largeness on the wings gives exactly the arrows prescribed. This is a classification of the quotient, not a lifting of full-order independent sets through these particular half-graphs.

## Asymmetry forces an exact infinite staircase

If i→j but not j→i, build x_0,x_1,… from S_i and y_0,y_1,… from S_j so that x_r y_s is present if and only if r≤s. Choose x_r whose row is large in U_j, while avoiding the finitely many earlier y_s (each was picked with co-large nonneighbors in U_i). Then choose y_r adjacent to the finitely many x_0,…,x_r and with co-large nonneighbors in U_i. Both intersections are large and support distinct choices. If the ultrafilters avoid all bounded initial segments of their wings, the sequences can also be made increasing. Conversely finite row rank prevents asymmetry: the finitely many row and column bit patterns picked by the two ultrafilters give the same common entry in either order. Thin changes ignored by both ultrafilters rowwise and columnwise also cannot create asymmetry from such a skeleton.

## Exact finite rigidity of that staircase

Let H be the n×n binary matrix H_(i,j)=1[i≤j]. Over *any field*, change at most d entries of each row, allowing arbitrary replacement values. The minimum possible rank is exactly
```
floor((n+d)/(2d+1)).
```
The same minimum holds when every column is also limited to d edits. For the upper bound, split successive indices into blocks of length 2d+1, and replace the rows within each block by the original median row. This costs at most d changes in each row and each column. Treat a remainder of more than d similarly, choosing a middle row; a remainder of at most d may instead have every row zeroed, at cost at most d in each row and column because these are the final rows. The rank is the number of retained distinct step rows, at most the formula.

For the lower bound, use the rows numbered 1,1+(2d+1),… stopping at n−d. They are independent after any such changes. In any nonzero combination of s of the selected rows, consider the unmodified combination. Its cumulative coefficients on the s consecutive runs begin nonzero and cannot have two consecutive zero runs: the step between runs adds a nonzero coefficient. Each interior run has length at least 2d+1, and the final run has length at least d+1. For s=2h the first s−1 runs contain at least h nonzero ones, giving more than sd nonzero coordinates. For s=2h+1, either those first 2h runs contain at least h+1 nonzero ones, or they have exactly h and alternate, ending in zero; then the final run is nonzero. In that case the number of nonzero coordinates is at least h(2d+1)+(d+1)>sd. But all replacements in the chosen combination affect at most sd coordinates. Thus no combination can vanish. The stated number of selected rows proves the bound.

Consequently the elementary staircase forced by a genuinely noncommuting pair of wing limits cannot be repaired to rank bounded independently of panel size with a bounded number of edits per physical row. This is a finite obstruction to one escape route in the infinite fusion approach, not a bound on every possible Darby exterior palette.
