# No fully covered first-rung bank with t<s beats the minimum-cross bank

Use [Euler's residual forest theorem](https://github.com/eliottcassidy2000/math/blob/3301499925c5f0d7aeedc6fd83195d21c68c2cc4/research/gilbreath-covered-first-rung-core-forest-obstruction.md), retaining the **unused internal omission degree** of the active centers. For a fully covered bank at demand 2s−1, at cross count s+t with t<s, let F be the high-to-high bipartite core after deleting A's active centers. Write g for its cycle rank, c for its number of components (including isolated core vertices), and Q for the high-high edges at the deleted centers. Let R be maximal with R(R+1)≤s.

**Result. No fully covered bank with t<s beats the s-cross incumbent.** The preliminary cycle-rank inequality, useful for the proof and for locating the obstruction, is that any hypothetical improving bank at R≥4 must satisfy
```
g ≥ s−R²+2R−8+c+Q ≥ s−R²+2R−7 ≥ 3R−7.
```
The remaining ingredient is that at least one high B vertex serves a leaf on A. Keeping its single missing exception in the count rules out the entire surviving range, not just fixed cycle rank. The theorem does not apply when a full cross-graph vertex is isolated or when t≥s.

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

## Close the surviving range: one exceptional unit is necessarily unavailable

Let η=2M+2−(s−2R)≥0 be the slack in the incumbent. There is at least one leaf in A since the cross graph is fully covered and t<s. All cross leaves have high neighbors, so at least one high B vertex is not leafless, and **E≤m+b−1**. Retaining this lost unit and η in the second budget sharpens it to

```
Z ≤ m−c+g−2d−1−η,      b ≤ 2y−1−η.
```

Repeating the same degree comparison gives the stronger joint constraint

```
g ≥ s−3R+c+Q+2+2η − [r(r−1)+y].
```

Because g≥1, the residual bipartite graph also satisfies H≥g+2√g+1+Q: in each cyclic component of size n_i, its rank g_i≤(n_i−2)²/4, and summing n_i−1 over those components costs at least 2√g+1. We retain Euler's upper bound H≤4R−4 for any improving bank with t<s.

**Case y=2, R≥4.** Here b≤3 and the last displayed lower bound gives g≥3R−6+c+Q. Since H=g+m+b−c+Q, we get m+b≤R+2. If b=2, simple bipartiteness gives g≤m−1≤R−1. If b=3 it gives g≤2(m−1)≤2R−4. Both contradict g≥3R−5; b≤1 has no cycle.

**Case y≥3, R≥4.** Now 0≤r≤R−3, so r(r−1)+y≤max(R,R²−7R+15). For R≥5 the second endpoint dominates, giving g≥5R−12. For R≥8 this already meets or exceeds 4R−4, contrary to H>g. For R=5,6,7 use the stricter H≥g+2√g+1: its lower bounds at g=13,18,23 exceed respectively the caps 16,20,24. At R=4 use the endpoint R=4, which gives g≥s−13≥7 and hence H>12. This rules out every y≥3.

**Small even shores.** For R=3, y≥2 leaves r≤1 and r(r−1)+y≤3, so g≥s−9+2η. At s≥14 this exceeds what H≤8 can afford. At s=12 the exact M=3 gives η=2, also impossible. For R=2 use r(r−1)+y≤2, so g≥s−5+2η; at s≥8 this is incompatible with H≤4. At s=6 the exact M=1 gives η=2. At s=4 the [complete width-eleven spectrum](https://github.com/eliottcassidy2000/math/commit/db04023674331193d9c3abd41ec8b6d573679632) gives the exact first-rung cost 16 with no cheaper bank of any topology.

Thus all fully covered candidates with t<s are excluded. The named exceptional-vertex correction is essential: if that last B unit is permitted in the inequality, y=2 still leaves a spurious four-vertex B core.

## Three archive comparisons

- [Witt pendant-star prime budgets](https://github.com/eliottcassidy2000/math/commit/ade5d70be4a8c33430b500542da4b84c9a21ce86) already give an exact **cycle-rank surcharge** rather than just a vertex-cover price. Here rank likewise prices an obstruction, in the different direction of which banks could beat a local incumbent.
- [The Erdős 40 analytic scale gap](https://github.com/eliottcassidy2000/math/commit/5906ca1a2e7493e2d4b5d7b5a9ebcd236a86a8e4) forces compatibility across scales rather than letting each scale realize equality in isolation. Here two bounds on the same unspent omission budget Z must be met simultaneously.
- [Named Zeckendorf wraps](https://github.com/eliottcassidy2000/math/commit/e655a6867bc6ac66f9df8642d87906df2296c4da) distinguish cycle type from the actual correspondence. Here rank alone is not the input invariant: the named deletion of the active centers decides which cycles count.

This is a graph read-bank obstruction, not information about the frequency of prime runs or a proof of the prime-2 wall.
