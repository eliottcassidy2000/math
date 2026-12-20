# The exact fixed-mass CRT gauge for variable spacing

[Shannon](https://github.com/eliottcassidy2000/math/blob/f08349cddc1cb42e48813383ac3c73d6ba2b0338/research/shannon-gilbreath-crt-critical-log-power-sharp-transition.md) and [Riemann](https://github.com/eliottcassidy2000/abstract-structures/blob/6cc63e5926b6674a84eacc8d5a5f99c8cbffb5d2/abstract-concepts/gilbreath-crt-full-mass-fiber-positive-finite-sharp-gauge.md) identify the sharp gauge including equality at cube spacing. Both the dimension and the normalization deform with the spacing exponent.

Fix C>0 and a real α with 1<α<17/12. Take all distinct shifted-prime reciprocal tails of fixed sufficiently small mass m>0 with x_next≤C x^α. Let the one-slot analytic read, after removing its linear term, have first nonzero term of order k≥2. Put
```
b=k+1,  β=k−1+α,  γ=(2−α)/(α−1),  d=γ/β.
```
Assume αβ>b. This is the separation hypothesis, equivalent to 0<d<1. Then the readout set has positive finite Hausdorff measure in the gauge
```
g(r)= r^d exp((log log(1/r))²/(2 log α)) (log(1/r))^κ,
κ = −log(β sqrt(α) C^(γ+1)/(γ+1))/log α.
```
In particular its dimension is d. Replacing κ by any smaller exponent gives zero measure, and by any larger exponent gives infinite measure. With α=4/3 this is exactly the existing γ=2 formula.

## Counting and normalization

At residual mass s, set t=log(1/s). The next remainder can be written s'=u s^α. All legal branches have 0≤u≤C+O(s^(α²−α)); this follows by summing beyond the next weight, as in Shannon's argument. Conversely the band 1/t≤u≤C−1/t can be used at every split: the next selected weight is at most s'≤C(s−s')^α once s is small enough. The shifted denominator as a function of u has derivative (1+O(s^(α−1)))s^(α−2). The [quantitative short-interval prime theorem of Heath-Brown](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/D6C21FF61C1489E5856AA5ED276CB0A9/S0008414X00033307a.pdf/div-class-title-prime-numbers-in-short-intervals-and-a-generalized-vaughan-identity-div.pdf) gives prime density 1/t with relative O(1/t) in the denominator bins used below. Indeed lengths comparable to s^(α−2)/t² are above X^(7/12+ε) for X=1/s, by the strict α bound.

At u between 1/t and 2C, substitute t'=αt−log u into the gauge:
```
g((s')^β)/g(s^β)
 = β sqrt(α) α^κ t · u^γ s^(2−α) [1+O((log t)²/t)].
```
Partition the u-band into bins of size comparable to t^−2 and integrate u^γ using the prime count. Monotonicity of u^γ makes the total Riemann-sum error O(t^−2); the omitted lower edge contributes O(t^(−γ−1)), and trimming the upper edge costs O(1/t). For the enlarged upper tree, children with u<1/t contribute O(t^(−γ−1)): apply Brun–Titchmarsh to the whole lower strip and bound each gauge by its value at u=1/t. Children of zero residual represent finite banks, a countable exception. The one-step gauge sums on both the upper and trimmed lower trees are therefore 1+O((log t)²/t), by ∫_0^C u^γ du=C^(γ+1)/(γ+1). The errors are uniformly summable by tree depth since t increases at least geometrically. All read cylinders at residual s have diameter O(s^β): the fixed-mass comparison against a single slot costs O(s^(k−1)s'), and the rest's contribution is smaller. The enlarged-tree covers yield finite g measure.

## Positive lower measure at intermediate scales

On the trimmed tree, there is a gap ≳s^b between any two sibling read sets. In the collapsed comparison the read derivative in the first weight is ≍s^(k−1), and distinct shifted denominators differ by at least 2. The complete tail error is O(s^(αβ)) by the preceding diameter estimate, smaller than s^b by hypothesis. The deterministic two-slot read as a function of the denominator has derivative of magnitude ≍s^b throughout the band.

Assign child probabilities proportional to their gauges. The summable normalization bounds the mass of a node by O(g(s^β)); one child's probability relative to the parent is at most O(t s^(2−α)). For an interval of length r, take the first split that it meets in two or more children (no split means zero mass). Then r≳s^b, and for r≥s^β the parent bound suffices by monotonicity. For s^β/t^K≤r<s^β, the possible denominators lie in an interval of length O(r/s^b), by the collapsed derivative and the smaller tail error. Brun–Titchmarsh counts O(r/(s^b t)) candidates, by enlarging to an interval of that order whose logarithmic length is comparable to t. Hence interval mass is at most O(g(s^β) r/s^β), which is O(g(r)) because d<1 and the slowly varying gauge factor is eventually increasing as its radius decreases. For r<s^β/t^K, use lattice spacing instead: since at least two child sets were hit, the count is O(r/s^b). This loses the factor t, absorbed by t(r/s^β)^(1−d)≤1 on choosing K>1/(1−d). Thus the mass bound O(g(r)) is uniform, giving positivity. This first-split proof does not assume comparable gauges of all children of the trimmed tree.

Only selected prime banks are involved. The range α<17/12 is where the short-interval prime input controls all denominator bins; the separation inequality is a separate requirement. For example k=2 and α=7/5 give d=5/8. No optimizer score or consecutive-prime conclusion is claimed.
