# The interleaved anchored intensity survives growing erasure budgets

In the [interleaved two-state model](https://github.com/eliottcassidy2000/math/blob/e8a4e74e8c3484271e48ceffffa33fab21cfbac0/research/gilbreath-cap-three-any-fixed-window-misses-persistence.md), fix lag r and stay probability a in (0,1). Put b=(1−a)/a. For a stationary window of length k≥r with preceding mark 1, let E be that the window has at most e marks. For any nonnegative integer e=e(k)=o(sqrt(k)) one has
```
P(predecessor=1 and E)
  ~ 2^(−r)(1−a)a^(k−r) · binom(k,e) b^(2e).
```
One can also replace binom(k,e) by k^e/e! in this same regime. This extends the fixed-budget intensity, not the full Poisson law with growing budgets.

Compare a word with exactly m marks to the anchored all-zero word. If all chosen sites avoid the first and last r cells and no two lie r apart, the ratio is exactly b^(2m). In general its ratio divided by b^(2m) lies between C^(−J−B) and C^(J+B) for some C≥1 depending only on a and r: J counts chosen lag-r edges and B counts chosen sites among the first and last r. Indeed every chosen lag edge replaces two putative changes by no change; the anchor and boundary affect only those finitely many boundary vertices. No other transition changes the ratio.

For a uniform m-subset, P(B>0)≤2rm/k. Also, for any fixed C, E[C^J]=1+O_C(m²/k) uniformly for m≤e. Expand C^J as the sum over subsets of chosen edges with weight (C−1) per edge. A subset of ℓ edges with c path components uses ℓ+c sites; its probability of being chosen is at most (m/k)^(ℓ+c). The lag-r graph is a union of paths, so the number of such subsets is at most k^c binom(ℓ−1,c−1)/c!: choose ordered left endpoints and then positive component lengths. Summing first over ℓ≥c gives an upper bound exp((C−1)m²/[k(1−(C−1)m/k)]) for large k. The lower bound is one. The same estimate for C² and Cauchy–Schwarz control the additional multiplicative boundary factor, since B≤2r. Thus the total mass of words with exactly m marks is the all-zero anchored probability times binom(k,m)b^(2m)(1+o(1)), uniformly over m≤e. For m>0 consecutive terms have backward ratio m/[(k−m+1)b²]=o(1) uniformly, so the highest term dominates. Finally exp(O(e²/k))=1+o(1) gives the factorial substitution.

The correction scale is the probability that two rare marks touch along a named lane, not the density of marks in the whole tape. This is a synthetic cap-three statement, not a prime-gap model.
