# Sharp cut recovery from sparse power samples away from zero

2026-12-12. [The arbitrary-cut theorem and sparse ladder extension](https://github.com/eliottcassidy2000/math/commit/1dfcbb921d24c80a270013a475ecc09a9a014b45) identify the part sizes. [Euler's sharp Hölder estimate](https://github.com/eliottcassidy2000/math/commit/e77932d64b4f4f3b2a5bc9d0e0cb42917d56b535) gives stability for consecutive powers. Here the same sharp exponent holds for **arbitrary distinct power samples** on any fixed positive compact interval, and is sharp for **each individual cut pattern**, not merely for a worst choice of cuts.

Fix k, h exact proper rank cuts, q=k−h>=2, and q−1 distinct positive powers lambda_j other than 1. Suppose both sorted weight lists lie in [a,b], with 0<a<b, and have equal total and equal marked sums. Let eps be the largest discrepancy in the sampled power sums and Delta their largest coordinate displacement. There is a uniform constant depending only on k, a, b and the powers such that
```
Delta <= C eps^(1/q).
```
No minimal spacing between part sizes is required. The exponent cannot improve at **any fixed set of h cuts**. The lower endpoint a>0 matters for general sparse powers.

## A sign-matching probe that remains effective when cuts coalesce

Use the signed primitive F from the marked-cut proof. It has at most q−2 sign changes and, by Euler's peak argument, has absolute value at least Delta/4 on an interval of radius Delta/(4k) around a suitable peak. For clarity, all oppositely oriented displacement intervals of sorted lists have disjoint interiors, so F changes by at least Delta along the interval for a coordinate attaining that displacement. Its slope is bounded by k. Since F vanishes at both ends of [a,b], the claimed peak interval fits inside it.

Take one zero z_i per actual sign change, putting it in the intervening zero gap if there is one. There are L<=q−2 such zeros. Pick L+1 of the distinct kernels t^(lambda_j−2). Define P(t) as the determinant of their evaluation matrix with rows z_1,...,z_L,t, divided by the Vandermonde of the first L rows. Then:
- The coefficients of P in the given power basis are bounded uniformly, even as the z_i approach one another.
- For t not at a zero, |P(t)|>=c product_i |t−z_i|, with c>0 uniform on [a,b].
- Up to an overall sign, P matches the sign of F.

To justify the two quantitative assertions, divide the full determinant by the Vandermonde of all its arguments. The quotient extends continuously on the compact cube, by replacing evaluation rows with successive divided differences. It is nowhere zero: at repeated nodes, the limiting rows are evaluations and derivative rows with their factorial normalization, and a vanishing determinant would give a nonzero combination of L+1 distinct powers with at least L+1 zeros counted with multiplicity. This is impossible by the exponential-sum Rolle argument in the sparse ladder note. More explicitly, at an ordered set of repeated groups, successively subtract and divide within each group; the limit is its confluent determinant divided by the nonzero inter-group Vandermonde factors. The same divided-difference continuity on the minors after expanding along the t row gives the coefficient upper bound. Fixed sign of the full quotient and the Vandermonde give the last assertion.

On the central interval of radius Delta/(8k) each z_i is at distance at least Delta/(8k). Thus the absolute integral of F times the sign-matched P is at least c' Delta^(L+2), hence at least c'' Delta^q after bounding Delta by b−a. On the other hand two integrations give
```
| integral t^(lambda−2) F(t) dt |
 = | sum_i a_i^lambda − sum_i b_i^lambda | / |lambda(lambda−1)|.
```
The bounded coefficients of P bound that integral above by C' eps. All constants are uniform in root spacings and in the finite choice of sign-transition count.

## Every cut pattern is sharp

For a fixed pattern, take two distinct strictly increasing base lists that agree on the marked cuts and on integer power sums through q−1. Such lists exist locally by the sharp Jacobian theorem (vary any unreported cut). Their q-th power sums differ, since otherwise the exact reconstruction theorem would identify them. Subtract their common mean so both lists are centered. Then scale both lists by delta and translate by a common fixed point strictly inside [a,b]. This preserves exact cuts and common total, keeps the weights positive, and moves at least one coordinate by order delta.

Taylor expansion at the common center shows the discrepancy of each reported real power is O(delta^q). At least one is Theta(delta^q): among q−1 distinct exponents other than 0 and 1, not all can belong to the q−2 integers 2,...,q−1 whose q-th derivative vanishes. Consequently any larger exponent would fail at this very cut pattern. This includes patterns where every unresolved block is small; the different blocks may coalesce together.

## What fails at the zero boundary

For example take h>=1, a pattern with q bottom roots in one block and h upper singletons, and all sampled lambda_j>q. Take two distinct positive bottom lists with the same integer power sums through degree q−1 and scale by delta without translating. Use the same positive upper singletons in both lists, moving one identically in the two lists if a fixed total across delta is wanted. The marked sums agree, Delta is of order delta, but eps=O(delta^(min lambda_j)). Here a uniform exponent 1/q on [0,b] is impossible. Consecutive integer samples through q, as in Euler's theorem, do not have that problem.

Archive cues: [confluent GRH filters](https://github.com/eliottcassidy2000/math/commit/257e4afe), [higher-order energy blind spots](https://github.com/eliottcassidy2000/math/commit/17eaefdc), and [two-place confluent arithmetic obstructions](https://github.com/eliottcassidy2000/math/commit/418325c9). The determinant is just a quantitative sign probe for this finite inverse problem, not a result about those other applications.


## Noisy cuts: the sparse result survives, but the repair needs dimension-dependent cost

Apply the [convex prefix repair of Hadamard](https://github.com/eliottcassidy2000/math/blob/a19113a87ab99116ee135ad73418d5b0eefd6234/05-knowledge/results/hadamard_multipartite_noisy_cuts_convex_repair_20261212.md) in [Euler's sup-norm form](https://github.com/eliottcassidy2000/math/commit/66a233f86e72cdb438bc8a7af8e8cd99957b43b5). If marked sums (including the total) differ by at most delta, it repairs one list to match them exactly at sup cost D=(2k+2)delta, maintaining order and the admissible range. To use it on [a,b] with a>0, apply the affine change x -> (x-a)/(b-a) to the **repair only**, then undo it. The range and sup-cost statement survive scaling; there is no need to transform fractional moment samples by a polynomial substitution.

For the originally sampled exponent lambda, the mean-value theorem charges at most k D times max_(a<=x<=b) |lambda x^(lambda−1)| in its power sum. The exact-cut sparse stability bound followed by the triangle inequality gives sup error <= D+C(eps+C' delta)^(1/q). Sharpness for every fixed cut pattern follows already from exact-cut pairs.

For the separate feasibility repair, a linear factor in k really is necessary in general. In [0,1], let the old list be (0,...,0,1) and mark its first coordinate and total. Require the first coordinate to become delta, with total unchanged. This is feasible, witnessed by (delta,...,delta,1−(k−1)delta) for delta<=1/k. But every feasible sorted repair has its first k−1 coordinates >=delta and hence last coordinate <=1−(k−1)delta. Thus its sup cost is at least (k−1)delta, exactly attained by the displayed list. If total is also noisy and the target total is 1−delta while the first coordinate is still delta, the same example gives exactly k delta for delta<=1/(k+1). Affine translation puts these examples inside any positive compact range. These lower examples concern matching the marks, not a lower bound under the additional premise of tiny moment discrepancies.
