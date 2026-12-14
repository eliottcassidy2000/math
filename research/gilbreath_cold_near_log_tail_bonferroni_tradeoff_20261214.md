# A constant tradeoff for near-logarithmic actual-prime cold tails

[Weil's Bonferroni sieve](https://github.com/eliottcassidy2000/math/blob/5e6264d6c2e431a4697a263da5cc6b9a4a6d5fd6/research/weil_gilbreath_near_logarithmic_cold_run_uniform_tail_20261214.md) removes the full-wheel restriction and gives a cap-free bound at k=log X/(10,000 log log X). Keeping the factorial in the intersection count gives a quantitative tradeoff at k of order log X/log log X.

**Example.** Put L=log X and k=floor(L/(8 log L)). The number of primes in [X,2X] starting at least k−2 exact successive ±2 gap changes is O(X exp(−4k/25)), without a first-gap restriction. The threshold length in this example is larger than Weil's displayed example; it does not by itself say the shorter threshold has this stronger exponent.

## Parameter tradeoff

Use a sign-menu growth bound rho (e.g. [154/125](https://github.com/eliottcassidy2000/math/blob/a9195a12f84b5133135e849cffe806667901d33f/research/gilbreath_cold_sign_wheel_entropy_two_sided_rational_20261214.md)). Fix gamma>2, s>0, k=floor(kappa L/log L), u=log(gamma/2), and set
```
v=min(u, s log(s/(e u))).
```
If kappa·s·gamma<1 and 0<eta<(v−log rho)/2, the same count is O(X exp(−eta k)).

*Cut off the first gap.* A launch with first gap g>G=exp(eta k) spends length >G in its disjoint actual prime-gap interval, so there are at most X/G+1 such launches. With g≤G, the marked g and signs give O(G rho^k) candidate offset tuples. Keep the ones with strictly increasing offsets. Their spans are O(k(G+k)), so their discriminants (products of pair differences) have log size O(k³).

*Choose the sieve band.* Use primes z<p≤y with z=L², y=L^gamma. For a fixed tuple let nu_p be its distinct offset count modulo p. A lost distinct class costs at least one collided pair, giving
```
sum (k−nu_p)/p ≤ log(discriminant)/(z log z) = o(k).
```
By Mertens the reciprocal mass of the band tends to u. The auxiliary independent-event mean mu=sum nu_p/p is (u+o(1))k, and the independent zero-hit probability is at most exp(−(u−o(1))k).

*Count the truncated intersections with their factorial.* Let r be the smallest even integer ≥sk. The upper Bonferroni main term exceeds the independent zero-hit probability by at most mu^(r+1)/(r+1)!, hence it is ≤exp(−(v−o(1))k). The CRT count for an intersection of j forbidden primes has rounding error ≤k^j, but its primes form an **unordered set**. The total rounding error obeys
```
sum_(j≤r) binom(pi(y),j) k^j
 ≤ sum_(j≤r) (k y)^j/j!
 ≤ (r+1)(e k y/r)^r
 = exp((kappa s gamma+o(1)) L).
```
The cancellation of log k against log r matters at this scale. Summing the per-tuple bound costs exp((eta+log rho+o(1))k), which is X^o(1). The strict two parameter inequalities make the small-gap total O(X exp(−eta k)); the same bound already holds for the large-gap part.

For the example choose (kappa,s,gamma,eta)=(1/8,2,7/2,4/25). The CRT exponent is 7/8. Here u=log(7/4), v>0.54, and log(154/125)+2eta<0.53. This leaves positive margins without delicate prime-sum constants.

This is a uniform upper-tail statement about actual consecutive-prime launches, not a maximum run length, a bound on arbitrary residue-only strips, or a bound at the prime-2 wall.

## Solve the tradeoff exactly for this certificate

Let h=log rho and a=h+2eta. To satisfy the two Bonferroni inequalities one needs u>a and s log(s/eu)>a. For a fixed u>a the smallest limiting s is a/W(a/(eu)), where W is the positive inverse of w exp(w). It is increasing in u. Since gamma=2exp(u) also increases with u, the cheapest choice is the limit u down to a. Let w0 be the unique positive root of w0(log w0−1)=1, about 3.59112. The limiting s is w0 a. Thus the exact open frontier of **these parameter inequalities**, not of the prime problem, is
```
kappa < 1/(2 w0 (h+2eta) exp(h+2eta)).
```
For rho=154/125 this permits k=floor(L/(2 log L)) with rate exp(−k/200): one interior witness is u=0.22 and s=0.79. Its CRT budget is below 0.985 and v−h−2eta>0.001. As eta decreases to zero, the limiting feasible kappa tends to 1/(2 w0 h exp(h))≈0.542. This is a ceiling of the stated inequalities, not an assertion that the underlying method cannot be improved.

When comparing bounds on the common absolute scale L/log L, the decay coefficient is kappa·eta. Its supremum in this certificate is
```
(a*−h)/(4 w0 a* exp(a*)),    a*=(h+sqrt(h²+4h))/2.
```
Indeed differentiating (a−h)/(a exp a) yields a(a−h)=h at the unique maximum. At rho=154/125 the supremum is about 0.0249595. For a certified interior point take kappa=0.136, eta=0.18, u=0.57, s=2.05, giving coefficient 0.02448. These tradeoff points can be compared with [the independent explicit examples of Heraclitus](https://github.com/eliottcassidy2000/math/blob/0be8210ec92aade0a50d17aa78d0b2c501cab677/research/heraclitus_gilbreath_cold_run_optimized_bonferroni_constants_20261214.md).
