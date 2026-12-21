# Logarithmic dimension gives a discrete bonus-simplex staircase

This treats the intermediate regime between the [fixed-dimensional jump](https://github.com/eliottcassidy2000/abstract-structures/blob/91bc8493d8dedb86c28204806217c8b928137abe/abstract-concepts/gilbreath-bonus-simplex-width-transition.md) and the [proportional-dimensional exact balance](https://github.com/eliottcassidy2000/abstract-structures/blob/d4c04455869d3b3b82c007d4646dfec1c8fbe7ba/abstract-concepts/gilbreath-bonus-simplex-proportional-dimension.md). The bonus is unrestricted here; this differs from taking c=q−2 in the actual finite palette theorem.

Let T(n)=binom(n+d,d), b=floor(L/2), ε=L mod 2, η=L·2^(-d). The last positive split at coexistence with full concentration maximizes
```
C(v) = (T(L−v)T(v)−T(L))/(T(L)−T(L−v)),  1≤v≤b.
```
Suppose d=log₂ L+O(1). Every optimal v has v=b−j with j bounded. If η tends to η₀ and parity is fixed, then away from half-integer ties j is eventually the nearest nonnegative integer to **η₀/4−ε/2**. In particular, the first loss of exact balance is at η₀=2 for even width and η₀=4 for odd width. The entire staircase has step spacing 4. For example η₀=3 selects one below the center on even widths, but the center on odd widths. At a nominal boundary η=4j+2(1+ε)+O(1/L) the larger displacement j+1 wins: the first finite-size bias is toward the bonus shore receiving still less width.

## Localization to bounded displacement

Put M=T(L), P(v)=T(L−v)T(v), and r(v)=T(L−v)/M. Products give
```
P(v+1)/P(v)−1 = d(L−2v−1)/((v+1)(L−v+d)),
r(v) ≤ exp(−dv/(L+d)).
```
For v≤L/log L, C(v)/C(b)=o(1): the numerator is bounded by P(floor(L/log L)), while 1−r(v)≥d/(L+d), and P(floor(L/log L))/P(b)≤(O(1/log L))^d by the d-factor formula for T. Also M/P(b) is smaller than every fixed inverse power of L, by the same formula or Stirling. For L/log L≤v≤L/3, the denominator factor 1−r(v) is bounded away from zero and P(v)/P(b)≤P(floor(L/3))/P(b)=(8/9)^(d+o(d)); these positions also lose.

For L/3≤v<b and b−v≥sqrt L, the relative gain in P on a forward step toward b is Ω(d/ L^(3/2)). The denominator's relative increase is O(d r(v)/L), using r(v+1)/r(v)=(L−v)/(L−v+d). Uniformly here r(v)≤(2/3)^d exp(O(d²/L))=O(L^(-log₂(3/2))). Since log₂(3/2)>1/2, the forward step improves C whenever its numerator is positive. For v within sqrt L of b, r(v)=O(1/L), so the denominator changes by O(d/L²). The numerator gain is Ω(d(b−v)/L²). Thus forward steps still improve C whenever b−v exceeds an absolute constant depending only on the bound on |d−log₂ L|.

## The last few lattice sites

For bounded j, multiply the last j adjacent P ratios and use the same last j ratios for r. This gives
```
log(P(b−j)/P(b)) = −4d j(j+ε)/L² + O(d²/L³),
r(b−j)−r(b) = (2dj/L)·2^(−d)·(1+O(d²/L)).
```
The effect of subtracting M from P is smaller than every fixed inverse power. Taking the difference of the logs of the denominators therefore gives
```
(L²/d) log(C(b−j)/C(b)) = 2ηj−4j(j+ε)+o(1).
```
The concave quadratic gives the nearest-integer rule. For the nominal tie, retain the next term in r(b):
```
r(b) = 2^(−d) [1 + d(d+1)/(2L) + εd/L + O(d⁴/L²)].
```
This follows by multiplying (L−b+i)/(L+i) for i=1,…,d. In the scaled comparison of j+1 against j it contributes +ηd²/L, whereas the adjacent P expansion, the other adjacent r factors, and the denominator expansion each have error O(d/L) or smaller. That positive correction resolves nominal equalities within O(1/L) in η. The proof is for the abstract finite width objective only.
