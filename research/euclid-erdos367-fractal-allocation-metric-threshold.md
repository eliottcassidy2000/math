# Erdős #367: a fractal menu interpolates between prescribed and fully flexible Pell allocations

[Heraclitus's flexible-allocation theorem](https://github.com/eliottcassidy2000/math/blob/c694b8a1cad34f21318eec65b7acf93732ea8cee/research/heraclitus-erdos367-flexible-allocation-pell-threshold.md) changes the dyadic search window from order H_e/e to H_e/e². There is a continuum of intermediate thresholds: restrict the allocation δ to a fixed Ahlfors s-regular compact subset F of [0,1], where 0<s<1. For example the middle-thirds Cantor set gives s=log 2/log 3. The exact metric window has denominator **e^(1+s)**.

More precisely, use a=2+√3, T_e=5^(e+1), H_e=6T_e, c_e=log(T_e)/log(a). A hit is a positive m in the common progression m≡3 mod 6 and m≡5^e mod T_e, within 1/8 of
```text
2^(j+1) λ + 2c_e − (2/3)(1+λ)c_e δ,    δ∈F.
```
Let G(e)>0 satisfy G(e+1)/G(e)→1, and J_e=floor(H_e/(e^(1+s)G(e))). For almost every λ>0:
- If Σ 1/(eG(e)) converges, only finitely many e have a hit for any 1≤j≤J_e.
- If it diverges, infinitely many e have a hit with J_e≤j<2J_e.

This is a convergence/divergence statement about the marked calibration, not an upper bound or a solution to #367.

## Marked strips at one scale

Work on a compact interval of positive λ. An Ahlfors s-regular set has a probability measure with mass comparable to r^s in each radius-r ball centered on F. Consequently an `η/e`-separated maximal net has ≍e^s points, and a δ interval of length r contains O((1+er)^s) net points, uniformly in position. These facts follow by comparing disjoint balls around net points with the mass of a containing ball (and using maximality for the global lower bound).

For fixed j,m,δ the root of the calibration equality is
```text
λ(j,m,δ) = (m−2c_e+(2/3)c_e δ)/(2^(j+1)−(2/3)c_e δ).
```
When a hit can occur on the compact interval, 2^j ≫ H_e, since m≥5^e and the offset is O(e). In this range, at roots on or near the compact interval, the derivative in δ is positive and comparable to e·2^(−j), and each target strip has width comparable to 2^(−j). Taking η a sufficiently large fixed constant gives disjoint inner strips at distinct net points for the same m; different m groups are also disjoint because e≪H_e. To cover all δ use instead a maximal 1/e net and a fixed enlargement of the tolerance, which covers each root by the derivative bound. Thus the measure per depth is O(e^s/H_e). Summing at j≤J_e and then over e proves convergence.

## The local packing estimate recovers the exact divergence threshold

Inside a parent dyadic interval I from the preceding valuation stage, keep complete m groups inside I, and for each net point keep a dyadic cell of length ≍2^(−j) lying wholly inside its inner strip. Such cells can be chosen at depth j+C, with fixed C. Because J_e/J_(e−1)→5, every j in the new block sees many complete m groups in every preceding-stage cell. Thus conditioned on I the retained event at j has probability ≍e^s/H_e.

For j<k, condition further on one retained cell Q at j. Its length is ≍2^(−j). Complete m groups for stage k contribute at most O(e^s/H_e) of its length. Only O(1) boundary groups remain: the δ offsets span O(e) in target coordinates while group spacing is H_e. In each such group Q can meet only net points in a δ interval of length O(2^(k−j)/e), by the inverse derivative bound, enlarged by one strip width. The local packing estimate bounds their number by O(2^(s(k−j))). Their total width in λ, divided by |Q|, is O(2^(−(1−s)(k−j))). This summable error is the crucial improvement over bounding every boundary group by its full e^s strips.

Writing Z for the number of retained hits in the block yields, uniformly on every parent cell,
```text
E[Z|I] ≍ J_e e^s/H_e,
E[Z²|I] ≪_s J_e e^s/H_e + (J_e e^s/H_e)².
```
Conditional Cauchy–Schwarz gives a hit probability ≫_s min(1,J_e e^s/H_e). All previous success/miss decisions are determined at dyadic depth at most 2J_(e−1)+C, so successive conditional miss estimates multiply. Divergence gives infinitely many successes. A countable cover by compact intervals yields the result for almost every λ>0.

For s=0 the analogous fixed finite menu is the prescribed-allocation endpoint; for the interval F=[0,1] use Heraclitus's connected-strip proof rather than the summability argument above. The exponent 1+s measures the entropy of the permitted allocation addresses, not merely whether the allocation is chosen before or after the observation.

## Arithmetic consequence for the marked construction

Take G=1 and let L_i denote the i-fold natural logarithm. The divergent window has T_e comparable to j(log j)^(1+s). In the [existing deterministic transfer](https://github.com/eliottcassidy2000/math/blob/d5f2315637c3aa86b10e098efe70b217d021ac6d/research/erdos367-metric-pell-fourth-log-all-allocations.md#one-exceptional-set-including-the-fourth-log-endpoint), j is comparable to L₃(N) and log j to L₄(N). The product of its two site bounds therefore gives, along this family and for almost every main ratio λ, infinitely many N satisfying
```text
B3(N) B3(N+1) ≫ N^(3/2) · L₁(N)^(3/2) · L₃(N) · L₄(N)^(1+s) / L₂(N)^3.
```
Here B3 is the largest cubefull divisor, and the witness allocation in F may vary with N. The individual site factors retain the exponents δ and 1−δ on the common factor L₃(N)·L₄(N)^(1+s), so the continuum of allocation constraints interpolates between the prescribed and all-flexible constructions without claiming a new unrestricted upper bound.
