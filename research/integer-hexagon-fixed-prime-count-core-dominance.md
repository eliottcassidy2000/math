# Odd squarefree integer hexagon scales: the smallest divisor core dominates

Use the [divisor-ratio characterization of an optimal integer hexagon](https://github.com/eliottcassidy2000/math/blob/b53f4ca7fb6e855442f86e131a3de80cb7870f4a/research/integer-optimal-hexagon-divisor-ratio-and-semiprime-asymptotic.md): a scale has divisors in ratio [3/2,2]. The [three-prime result](https://github.com/eliottcassidy2000/math/blob/71045dbe2461907d04306d4b9ed2beb9ae17443e/research/heraclitus_integer_hexagon_three_prime_scale_profile_count.md) is the first case in which one fixed core can be extended by another prime. Here fix any number k of distinct odd prime factors and count **occupied scales**, not profiles.

Write
```
C2 = Σ 1/(pq), over odd primes p<q with q/p in [3/2,2].
C3 = Σ 1/c, over odd squarefree 3-prime hexagon scales c
                 with no qualifying prime pair among their factors.
```
Both converge and are positive (examples 15 and 665). The occupied k-prime count for k≥3 is asymptotic to
```
C2 · X (log log X)^(k−3) / ((k−3)! log X).
```
The count **without any qualifying prime pair** for k≥4 is asymptotic to
```
C3 · X (log log X)^(k−4) / ((k−4)! log X).
```
At k=3 the known cross-only answer has a different scale, X log log X/(log X)^2; there is no spare prime there.

## A core summability lemma

Cancel the common divisor in a witness pair of divisors. As the scale is odd, neither resulting divisor can be 1. Their product c is squarefree of some size r≥2 in prime factors, and each side is within a factor of two of sqrt(c). Call c a core, allowing multiple ways to certify the same core. For fixed r, the count through Y satisfies
```
C_r(Y) ≪_r Y (log log Y)^(r−2) / (log Y)^2.
```
Indeed if the two sides have a and r−a prime factors, group the smaller side into dyadic intervals [U,2U); both are ≤4U. The fixed-factor [Landau bound](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/912EC9C6F7F0978E0E40B93FB418934E/S0013091500021349a.pdf/div-class-title-a-simple-proof-of-a-theorem-of-landau-div.pdf#page=1) on each side gives O_r(U²(log log U)^(r−2)/(log U)^2); geometrically summing to O(sqrt Y) gives the claim. Constants absorb small Y. Partial summation gives summability of 1/c for every fixed r. Using the product of the disjoint sides is essential: counting ordered divisors before cancellation would not identify the fixed core.

## Extending cores, with uniform tail control

For one fixed r-core c and s=k−r≥1 extra prime factors, Landau's fixed-factor asymptotic and exclusion of any fixed primes give
```
(1+o(1)) (X/c) (log log X)^(s−1)/((s−1)! log X).
```
For uniform summation over c≤sqrt X, the upper bound is a constant times this scale, so the tail after any fixed core cutoff contributes at most its reciprocal mass times the natural scale. For c>sqrt X reverse the counting: the complementary product v≤sqrt X has s prime factors. The core estimate at X/v contributes ≪_r X(log log X)^(r−2)/(v log² X). Summing over v costs O_s((log log X)^s) by the standard reciprocal-prime bound and product expansion. This whole large-core tail is O_k(X(log log X)^(k−2)/log² X), negligible against both claimed main terms. When s=0 use the core estimate directly.

For the first theorem count the union of extensions from 2-cores. Any two distinct **fixed** 2-cores have union with at least three prime factors, so their intersection is lower order by Landau (or bounded if the union exhausts k). Finite inclusion-exclusion for the lower bound and then summability for the upper bound therefore give constant C2. All cores of size r≥3 contribute lower order by the same uniform bounds.

For the no-prime-pair theorem use only 3-cores without a pair, giving C3. In a fixed such core's extensions, a new qualifying pair meeting the core forces an extra prime into a fixed finite set, a lower-order event. A qualifying pair made entirely of extra primes also has lower order: apply the first theorem if s≥3, the 2-core bound if s=2, and impossibility if s=1. Intersections of fixed distinct 3-cores require at least four primes. The same finite-union plus reciprocal-tail argument now gives C3. Larger cores do not affect the main term. All counts are squarefree and odd; excluding 2 in Landau's formula is lower order.

This compares the precise prime-product wedge with the distinction between a fixed marked stride and a union of accumulating offsets in the [prime-run bound](https://github.com/eliottcassidy2000/math/blob/923291fed6e5294f5c8b7617ad0068f7d3a3789b/research/gilbreath-real-stride-prime-run-sparse-outlier-bound.md): a reusable fixed certificate can dominate a count without covering every instance. The count proves no such law for actual Gilbreath runs, and it says nothing about whether a Mondrian layout exists.
