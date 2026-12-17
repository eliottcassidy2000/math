# A sharp stability bound near the coordinate Pascal sparsity minimum

The [sharp endpoint budget](https://github.com/eliottcassidy2000/math/blob/149e8f7527880a1c12746d170ec135a5e26474e4/research/ramanujan-gilbreath-pascal-cover-sharp-sparsity-budget.md) has a stability law in its first nontrivial range. Let a matrix over any field have N nonzero entries, maximum support matching size k and rank r. Put
```
E = N−(3k−2r).
```
This is the excess endpoint budget over the sharp bound when k/2≤r≤k. Choose any maximum matching, place it on the diagonal of a k-by-k submatrix, and regard its off-diagonal support as a directed graph. **At most 3E matched positions lie in strongly connected blocks other than singletons and rank-one digons.** Moreover the number of cross-block entries plus the number of entries outside the selected submatrix is at most E. The factor 3 is sharp: a rank-two directed triangle with its three matched diagonal entries costs one unit of E and has three exceptional positions. Disjoint copies attain equality for any E. These patterns realize distinct geometric endpoints in the coordinate-bank construction, not actual prime routes.

## Split the excess exactly

For each strongly connected block I, let s be its size, m its off-diagonal entry count, rho its rank, h=s−rho, and e=m−2h. Order the blocks topologically. The full matrix rank is at least the sum of the diagonal block ranks: choose a full-rank minor in each block and combine them into a block triangular minor. With C cross-block entries within the matched submatrix and O entries outside it, one has the exact budget
```
E = sum_I e_I + C + O + 2(r−sum_I rho_I).
```

For a block, include the diagonal in the row degrees d_i. The matched permutation proof gives Σ_i 1/d_i≤rho. Subtract the linear lower bound for 1/d_i at d_i=1,2 to get
```
e = 2(rho−Σ_i 1/d_i) + Σ_i (d_i−1)(d_i−2)/d_i >= 0.
```
Thus every summand in the excess budget is nonnegative.

## Price each exceptional block

A singleton is already good. In a larger strongly connected block every off-degree is at least one. Write b=m−s=Σ_i(d_i−2).

* If b=0, the off-diagonal support is one directed cycle. Each row equation fixes one coordinate from the next along the cycle, so h≤1. Therefore either the block is a rank-one digon, or e≥1 and s=m=e+2h≤3e.
* If b>0, mark the vertices with off-degree at least two. Every directed forward path along the unmarked vertices reaches a mark: if it found an unmarked directed cycle, that cycle would have no outgoing arc and violate strong connectivity. Each unmarked row equation expresses its coordinate as a nonzero scalar multiple of its successor. Kernel vectors are therefore determined by their coordinates at the marks. There are at most b marks, so h≤b. Also (d−1)(d−2)/d≥(2/3)(d−2) for all d≥2. Thus b≤3e/2 and s=e+2h−b≤e+b≤5e/2.

Adding proves the 3E bound. As a sharper special case, if E=1 the only possible exceptional *strongly connected* block is a rank-two directed triangle. If it occurs, every other entry lies in the matched submatrix and inside a good block. If no such triangle occurs, the support is good blocks with just one cross-block or outside entry: an extra rank unit alone would cost two. For example 26 distinct endpoints at k=15,r=10 allow a triangle, four digons, and four singletons, but no larger exceptional component.

The argument transfers to the same no-wrap Pascal charts with retained pivots as the exact bound, since the coordinate endpoint matrix and its support are the inputs. For noncoordinate crops this is not a bound on endpoint counts without an additional dictionary.
