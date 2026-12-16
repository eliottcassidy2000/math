# The girth-fourth trace improves both conditional Moore-57 openings

The [balanced sign count](https://github.com/eliottcassidy2000/math/blob/bde68e6031c36817771e5e8fca504b1465681a45/research/ramanujan-moore57-both-complementary-factors-expand.md) obtains simultaneous Laplacian gap above 2. Keep the exact girth-fourth trace of an initial six-color prefix rather than bounding every sign by its operator norm. This certifies, for *any* matching and 2-factorization on a hypothetical Moore-57 graph, among 40,116,600 balanced choices:
```
both gaps > 16/5 : at least  1,316,600
both gaps > 3    : at least  8,916,600
both gaps > 2    : at least 29,716,600
```
In particular both openings simultaneously have at least 2,601 edges on every bisection under the first guarantee. This is a simultaneous lower bound; it is distinct from the stronger profile guaranteed for only one factor by [two-cut identities](https://github.com/eliottcassidy2000/math/blob/62ef08815c26a8f8cd3db1837148ca07485e8c42/research/moore57-factor-common-cut-spectral-margin.md).

## Save trace mass in the first six factors

For the first six signed two-factor adjacencies scaled by 1/2, let T be their sum. Its underlying graph is 12-regular and has no four-cycle. For *every* assignment of the six signs, every closed walk of length four is made from backtracks, so
```
tr T²/N = 12/4 = 3,
tr T⁴/N = (2·12²−12)/16 = 69/4,
||T|| ≤ 6.
```
The trace statements here are on the full N=3250-dimensional space; an upper bound on that expected exponential trace also bounds the trace on the nonprincipal invariant subspace. Sign symmetry replaces the expectation of exp(θT) by that of cosh(θT).

For |x|≤6 the positive power-series tail gives
```
cosh(θx) ≤ 1 + θ²x²/2 + (x/6)^4 [cosh(6θ)−1−18θ²].
```
Set θ=log 3; the coefficient of θ² after inserting the exact traces is positive, so θ²<121/100 yields
```
E tr exp(θT)/N
 ≤ 1 + (121/100)(3/2)
    + (69/5184)[(729+1/729)/2−1−18·121/100]
 < 737/100.
```
The other 22 signs can use the original [Golden–Thompson iteration](https://github.com/eliottcassidy2000/math/blob/bde68e6031c36817771e5e8fca504b1465681a45/research/ramanujan-moore57-both-complementary-factors-expand.md) with factor 5/3 per sign. The calculation applies to either sign of the whole sum Z. Thus the count of bad independent sign words with ||Z||≥t is strictly below
```
2^28 · 2N · (737/100) · (5/3)^22 · 3^(−t).
```
For t=109/5,22,23 this is less than 38,800,000; 31,200,000; and 10,400,000. The integer check for t=p/q and each proposed bound C is
```
(2^28·2N·737·5^22)^q < (C·100·3^22)^q · 3^p.
```
Subtract these from the balanced count without assuming conditional independence. On balanced words the two adjacency operators are (A+A_M)/2 ± Z, and the common center is at most 4 on the nonprincipal space. So the Laplacian gaps are >25−t, proving the three claims and the bisection bound.

The mechanism is four-step backtrack rigidity inside a chosen named prefix, not a claim about the graph existing or a changed physical query budget.
