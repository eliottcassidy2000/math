# The covered first-rung core needs square-root cycle rank, not just one cycle

Use [Euler's residual forest theorem](https://github.com/eliottcassidy2000/math/blob/3301499925c5f0d7aeedc6fd83195d21c68c2cc4/research/gilbreath-covered-first-rung-core-forest-obstruction.md), retaining the **unused internal omission degree** of the active centers. For a fully covered bank at demand 2s−1, at cross count s+t with t<s, let F be the high-to-high bipartite core after deleting A's active centers. Write g for its cycle rank, c for its number of components (including isolated core vertices), and Q for the high-high edges at the deleted centers. Let R be maximal with R(R+1)≤s.

**Any bank beating the exact s-cross incumbent at R≥4 must satisfy**
```
g ≥ s−R²+2R−8+c+Q ≥ s−R²+2R−7 ≥ 3R−7.
```
Thus no fixed cycle rank suffices as s grows. In particular, the residual graph needs at least five independent cycles already at R=4. The theorem is about the covered case with t<s; it says nothing about isolated vertices in the full cross graph.

## The extra accounting inequality

Use a,b for the numbers of high A,B vertices, m for inactive high A vertices, and r=a−m for active ones, naming A so no A cross leaf has positive omission degree. Let E,E_A count all exceptional (leafless, spending one extra omission) vertices and those on A. Let D count all internal omissions, and set
```
d=a−R,  Z=t−a−r−U,
```
where U is the sum of omission degrees over active A centers. The quantity Z≥0 because each active center of cross degree c_x spends at most c_x−3 internally, and Σ_high-A(c_x−2)=t−a. In fact the sum of cross excess c_x−2 over the inactive A vertices is at most Z.

The residual edge count is H−Q=m+b−c+g. Euler's incidence bound gives E≤b−1+g, and also trivially E≤m+b as every exceptional A vertex is inactive. Before relaxing U, the [active-center inequality](https://github.com/eliottcassidy2000/math/blob/b5a9d9da994cfad815934d893620a1f15adac06b/research/gilbreath-first-rung-covered-no-small-mixed-core.md) reads
```
2(D−t) ≤ s−2a−b−c+g+E−Z.
```
Strict improvement gives 2(D−t)≥2M+2≥s−2R. Substituting the two upper bounds on E yields both
```
Z ≤ 2g−c−1−2d,
Z ≤ m−c+g−2d.
```
On the other hand, every residual edge touches an inactive high A vertex, whose degree sum is at most 2m+Z. Hence Z≥ b−c+g−m. Together with the second upper bound this forces **b≤2(m−d)**.

We claim y=m−d≥2. If d<0 this follows from Euler's necessary residual cycle, which in particular needs m≥2. For d≥0, y≤1 would force b≤2. A simple bipartite graph on m,b sites has cycle rank at most (m−1)(b−1), so g≤m−1≤d, contradicting d≤g−1 from the first upper bound on Z. This proves the claim.

All internal omissions on A are on its high vertices. The active degree sum U is at most r(r−1)+Z+E_A: the first term allows every active-active edge, while inactive omission degrees can spend at most their excess Z plus their exceptional units. Also t=s−a+m−c+g+Q by the residual incidence identity. Substitute these facts into U=t−a−r−Z and use Z≤m−c+g−2d:
```
g ≥ s−3R+d+c+Q−E_A−r(r−1)
  ≥ s−3R+c+Q−[r(r−1)+y].
```
Here E_A≤m, r=R−y and 0≤r≤R−2. The convex quadratic r(r−1)+y=r²−2r+R has maximum at an endpoint, namely max(R,R²−5R+8), which is R²−5R+8 for R≥4. This proves the stated cycle-rank inequality.

## Quantitative exclusion by shore size

If a simple bipartite residual component has g_i>0 independent cycles on n_i vertices, then g_i≤(n_i−2)²/4. Summing over components gives m+b−c≥2√g+1. Therefore H≥Q+g+2√g+1. On the other side, [the mixed-core incidence upper bound](https://github.com/eliottcassidy2000/math/blob/418a04cb5af90e690ec693c904e7da6710281154/research/gilbreath-first-rung-covered-mixed-core-obstruction.md) gives H≤4(t−s/2−M−1)≤4R−4 when t<s.

Put g_0=s−R²+2R−7. **If g_0+2√g_0+1>4R−4, no fully covered competitor with t<s improves the s-cross bank.** This closes, for example, s=24,26,28,32 and s=114,116,…,130 in the R=10 band (the next band starts at 132). For the general R band, the condition always includes its upper end, not necessarily its lower end. They do not classify banks with an isolated cross vertex or t≥s.

## Three archive comparisons

- [Witt pendant-star prime budgets](https://github.com/eliottcassidy2000/math/commit/ade5d70be4a8c33430b500542da4b84c9a21ce86) already give an exact **cycle-rank surcharge** rather than just a vertex-cover price. Here rank likewise prices an obstruction, in the different direction of which banks could beat a local incumbent.
- [The Erdős 40 analytic scale gap](https://github.com/eliottcassidy2000/math/commit/5906ca1a2e7493e2d4b5d7b5a9ebcd236a86a8e4) forces compatibility across scales rather than letting each scale realize equality in isolation. Here two bounds on the same unspent omission budget Z must be met simultaneously.
- [Named Zeckendorf wraps](https://github.com/eliottcassidy2000/math/commit/e655a6867bc6ac66f9df8642d87906df2296c4da) distinguish cycle type from the actual correspondence. Here rank alone is not the input invariant: the named deletion of the active centers decides which cycles count.

This is a graph read-bank obstruction, not information about the frequency of prime runs or a proof of the prime-2 wall.
