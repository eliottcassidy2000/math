# Exact transition-ground bank counts and a finite one-lie capacity bound

Two results for the latent cyclic single-high observer. Neither proves prime realization or the leading Gilbreath wall.

## Fixed banks: two transitions split into two nonnegative walks

Use Euler's [physical doubled-ground model](https://github.com/eliottcassidy2000/math/blob/4828ffe908967ba8854470be188503a2b5a89446/research/euler-gilbreath-binary-single-high-transition-ground-doubles.md). There are K boundary marks, and a ground mark g. Each nonground pair has one interval; a pair incident to g has two physical intervals. A cut between opposite-output sites is the consecutive block of boundary marks between those sites, equivalently its complement. Its physical separation distance is the number of selected edges crossing it.

Suppose exactly two marks are transitions, g and v. Removing them leaves two ordered lists of neutral marks, read from g towards v, of lengths a and b, with a+b=K−2. For 2≤d≤K the optimum pays 2d−2. Every optimum buys both g–v lifts, exactly d−2 v-to-neutral reads, exactly d−2 physical g-to-neutral reads, and no other reads: apply the degree bounds at g and v and note that only their two common reads pay twice. The count below also constructs optima, since one may select the same d−2 neutral marks on each side of the two stars with just one lift each.

At neutral mark i let e_i∈{0,1} record its v edge and m_i∈{0,1,2} its g-edge multiplicity. With g on the chosen side and v on the other, a required cut consists of g and arbitrary prefixes of the two lists. Its distance is
```
d + Σ_(first prefix) (e_i−m_i) + Σ_(second prefix) (e_i−m_i).
```
All these cuts are required and no others are: a cut separates opposite-output sites exactly when it contains an odd number of transitions. Allowing either prefix to be empty forces each list's partial sums nonnegative. Their final sums add to zero by the two degree budgets, so each walk returns to zero. Conversely these conditions price every cut at least d.

Let E_n(x) count nonnegative length-n excursions, by steps and weights
```
+1: x,    0: 1+2x,    −1: 2+x,    −2: 1.
```
Here x marks e_i=1 and the factors of two are the two actual choices for m_i=1. Thus the exact number of *named physical* optimum banks, without quotienting by symmetry, is
```
[x^(d−2)] E_a(x) E_b(x).
```
Multiply out with a bounded-height walk recursion (height ≤n). At d=K every e_i=1. The excursions reduce to up/level/down with weights 1,2,1, and their counts are C_(n+1), the shifted Catalan numbers. For instance, the Catalan generating function C(z) gives E(z)=(C(z)−1)/z and the excursion decomposition gives E=1+2zE+z²E². The exact maximal-distance count is therefore C_(a+1) C_(b+1). With K=10 the split 4|4 gives 1,764 banks; 0|8 gives 4,862 banks; they have the same fixed price of 18. Exhaustive enumeration of both stars independently checked the coefficient formula for all 203 triples (K,a,d) with 3≤K≤9.

### Closed coefficient at every distance

Reverse each excursion and negate its increments. It stays nonnegative and now has increments −1,0,1,2. Append a final −1 step of weight x. The resulting walks are exactly preorder encodings of rooted ordered trees with n+1 vertices: the pending-child count starts at one and first reaches zero on the final step. The outdegree weight polynomial is
```
P(t)=x+(1+2x)t+(2+x)t²+t³=(x+t)(1+t)².
```
The unique cyclic rotation of any indexed step word of total −1 and increments ≥−1 whose partial sums stay ≥0 until its last step gives
```
x E_n(x) = [t^n] P(t)^(n+1)/(n+1).
```
The rotation has no stabilizer because total increment is −1, and all rotations preserve the local-choice weight. Equivalently use ordinary Lagrange inversion on the rooted-tree series. Expanding the factored polynomial yields
```
[x^q] E_n(x) = binom(n+1,q+1) binom(2n+2,q)/(n+1),  0≤q≤n.
```
Thus no walk search is needed even at intermediate distances: convolve the two explicit coefficient lists. If all distances 2 through K are pooled, the named optima count is E_a(1) E_b(1), a product of two ternary Fuss–Catalan numbers. In particular the same fixed split has binary Catalan counts at maximal distance and ternary counts when the distance mark is forgotten.

## Four or more transitions at maximal distance

If g is one of T≥4 transitions and d=K, every nonground transition must buy every incident physical interval. This already gives g degree 2(T−1). Set B=max(0,K−2(T−1)); an optimum adds precisely B among the 2(K−T) available ground–neutral lifts. **Every** such choice works. If g is alone among transitions on its shore, each neutral with m added ground lifts contributes at least min(m,T−1)=m, whatever its shore. Otherwise each neutral has a nonground transition on both shores, so pays at least one. For j transitions on the g shore (2≤j≤T−1) the transitions themselves contribute (j+1)(T−j)≥T. Thus the sharp count is binom(2(K−T),B). At K=10,T=4 this is 495 different 31-read banks. Unlike the two-transition count, this one is independent of the cyclic gaps.

## Adaptive reads: optimize the signed one-lie finite bound exactly

Take [Shannon's signed Pascal potential](https://github.com/eliottcassidy2000/math/blob/bf3b3ff3ec0a0bb5786514b837b47e32c8182c91/research/shannon-gilbreath-binary-transition-potential-arbitrary-lies.md), with at most h physical intervals per query, r pairs of transitions and m queries. Normalize A_0=1 and write A_1=−x. The necessary bound for x<m is
```
r/h ≤ (Σ_(j=1)^m 2^(m−j) max(1,j−2−x))/(m−x).
```
The right side is linear-fractional between consecutive integer breakpoints and therefore monotone or constant on each interval. For x≤−2, its numerator is −(2^m−1)x−m, a decreasing ratio as x increases. For x≥m−3 all summands use 1, so the ratio increases. (For m=1, just use the single breakpoint −2.) At breakpoint x=k−3 with 1≤k≤m, sum the geometric tail:
```
r ≤ h [(2^m + 2^(m−k+1))/(m−k+3) − 1].
```
The value strictly decreases from k to k+1 iff 2^k<m−k+1, with equality iff those sides are equal. Thus choose the first k≥1 with 2^k≥m−k+1. For h=1, ten queries allow at most 127 transition pairs, twelve allow at most 417. This optimizes this normalized potential family, not the finite decision tree. In particular it supplements, rather than replaces, [Shannon's no-reread asymptotic upper bound](https://github.com/eliottcassidy2000/math/blob/57ff0f961dafbe698fc44d9ef4b6f5e4cd94a1eb/research/shannon-gilbreath-all-lies-once-only-weighted-median-fresh-gap.md).

## Archive links used as operations
- [Catalan signed cycle-space decoder](https://github.com/eliottcassidy2000/math/commit/3948f8509eb8dd028d587e343643394f56f3bac3): eliminate saturated degrees first, then keep a marked residual compatibility test rather than merely counting edges.
- [The omitted-one central triangle tariff](https://github.com/eliottcassidy2000/math/commit/3c8e6ca54a223d8fd6ce7ef49503eb84aec28c5c) and the [exact prefix search follow-up](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-omitted-one-all-weight-prefix-formula.md): reduce a linear-fractional optimum to discrete candidates, then compare consecutive values to get one threshold.
- [Four Golay diagonal holonomies](https://github.com/eliottcassidy2000/math/commit/d60cff1b231e203939c2e9c1f4c347ca2a361d37): count conditional extensions by ordered local transfers with an explicit closure state. Here closure is at height zero separately on both marked arcs, not a trace over unmarked heights.
