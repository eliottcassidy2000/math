# One omitted three-quarter read folds only two thirds of the critical information

[Euler's three-quarter bank](https://github.com/eliottcassidy2000/math/blob/c24bd7daff6359d197b41acee35a12b1bc58f950/research/euler-gilbreath-three-quarter-bank-critical-window.md) has effective information 3λ at the critical scale M t⁴→λ, while the bank of M pair products has effective information λ. Omitting exactly one of the three-quarter bank's terminal reads changes the limiting expression. The missing bit folds only the extra component, leaving the paired component oriented.

Work in the independent interior residue model on the dyadic endpoint slice. There are B=2M pools; all ordinary pool means equal t and the marked mean is a=O(t). The complete three-quarter bank counts the fixed apex and has M/2 four-pool blocks. In each block write v₁,v₂ for its two named pair products and w for the product of the first signs in the pairs. Euler's ordinary block density relative to uniform is
```
1 + t² [v₁+v₂+w(1+v₁)(1+v₂)] + t⁴ v₁v₂.
```
Retain the M paired reads, but only M/2−1 extra reads. Over F₂ the extra read masks on the M/2 block w-coordinates are the first M/2−1 Pascal monomials: all except the monomial using every bit. Every retained monomial has even weight, and they are independent. Therefore these reads give exactly the w-vector modulo simultaneous flip, leaving all v-pairs untouched. This is a quotient by *one common sign*, not independent erasure of one block.

Put U=v₁+v₂, V=w(1+v₁)(1+v₂). Under uniform block coordinates their means vanish, E U²=2, E V²=4, and E UV=0. At t→0 with M t⁴→λ, the multivariate i.i.d. CLT gives
```
t² Σ U → G₁ ~ N(0,λ),     t² Σ V → G₂ ~ N(0,2λ),     G₁ independent of G₂.
```
The full likelihood and the globally flipped likelihood on w have log limits G₁+G₂−3λ/2 and G₁−G₂−3λ/2, jointly; the t⁴ linear terms vanish and the quadratic log correction tends to −3λ/2 in each case. The marked block can be replaced by uniform at O(t²) in TV before taking the limit. Each likelihood's second moment remains bounded, as in the full bank; averaging them preserves bounded second moment. The quotient likelihood is exactly that average by conditional expectation under uniform. Consequently the limiting TV is
```
(1/2) E | exp(G₁−3λ/2) cosh(G₂) − 1 |.
```
This retains a linear shift of information λ and folds a separate component of information 2λ. It is strictly between the paired and full-three-quarter curves for every λ>0. For the lower comparison, condition on G₁: the folded factor has expectation one and a nonconstant unbounded range, so absolute deviation contracts strictly on a positive-probability set of G₁. For the upper comparison, compare the two prequotient likelihoods: for G₂≠0 and G₁ in an open interval between their crossings of 1, their deviations have opposite sign, so averaging strictly contracts absolute deviation.

This is in the same independent-residue model as [the critical calibration curve](https://github.com/eliottcassidy2000/math/blob/12a0c591614867a0658937a2d06364d30ee0969a/research/gilbreath-calibrated-endpoint-critical-window.md); unlike a noisy scalar calibration it folds only an orthogonal part of the observed signal. The phase quotient itself is deterministic and can be applied to actual half-gap parity tables, but the Gaussian law is not an estimate for actual primes.

## Related archive mechanisms

- [Clock versus cokernel](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc): equality of one return clock does not permit quotienting all the other coordinates. Here exactly one common phase, not the pairs, is quotiented.
- [Short-cycle ledger](https://github.com/eliottcassidy2000/math/blob/d04e2df7303383763f10870c42d265967b770203/05-knowledge/results/chanpak_vitali_short_fiber_capacity_20261209.md): it matters which fiber is removed. In the Pascal case the missing degree-maximum row selects the exact two-point fiber.
- [Two-lattice marked comparison](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd): preserve the orientation in the part that is still measured, rather than folding both registers together.

## All offsets below three quarters: finite folds versus a diverging omission

Write N=M/2. Omit j extra reads from the full three-quarter bank, so the remaining extra rows are the prefix Pascal code C(N,N−j) on the N block signs w. The unobserved sign patterns form its binary dual, exactly the prefix monomial code C(N,j). Indeed the dot product of two monomials on the Boolean cube is zero mod 2 unless their supports union to the full bit set. The numerical indices of a monomial in each of the two proposed dual codes sum to at most N−2, so their bitwise union cannot be all ones. Dimensions then prove equality of the duals.

For **fixed j≥1**, let Q be the least power of two at least j. The sign flips in C(N,j) depend on only the low log₂ Q bits of a block index: they repeat a length-Q pattern h∈C(Q,j). Split Euler's V score by those Q lanes. The joint CLT now gives independent Gaussians Z₁,…,Z_Q of variance 2λ/Q and G₁ of variance λ, all centered and independent. Averaging the corresponding finitely many likelihoods proves the exact critical TV limit
```
(1/2) E | exp(G₁−3λ/2) · 2^(−j) Σ_{h∈C(Q,j)} exp(Σ_i (−1)^h_i Z_i) − 1 |.
```
For j=1 this specializes to the partial fold above. For j dyadic the sum factors as ∏cosh(Z_i). The bounded second moments used above still apply after averaging.

More strongly, if **j→∞** at any rate and still M t⁴=O(1), the entire surviving extra bank is asymptotically free in TV; it has precisely the paired-bank critical limit. This includes omission counts much smaller than any positive fraction of the bank. To see this without a growing-dimension CLT, take Q_ref to be the actual pair-register law times independent uniform w-coordinates, and then quotient by the flip group C(N,j). Given the named pairs, w signs are independent with posterior means that multiply the two first-sign posteriors. Discard the single marked four-pool block at O(t²) in TV, or equivalently give it mean t first. Thus the common *mean square* of the posterior w biases is
```
b = [2t²/(1+t²)]².
```
Conditional second moments of the averaged likelihood are computed by drawing two independent group flips, multiplying their signs, and averaging the independent pair outcomes. The product of two uniform group members is uniform, so exactly
```
1+χ² = E_{h uniform in C(N,j)} ∏_(i=1)^N (1+b (−1)^h_i).
```
The right side equals E exp(Nb R+O(Nb²)) with R the average block flip sign. Now Q→∞, and the uniform polynomial in C(Q,j) contains a fair constant and all log₂ Q independent fair linear coefficients (because j>Q/2 unless Q=1). Any two distinct positions therefore have independent fair flip signs. The repeated average R has mean 0 and variance 1/Q. Since Nb=O(1), Nb²→0, and |R|≤1, the exact second moment tends to one by bounded convergence in probability. The total-variation comparison follows. At criticality, it is therefore the *number of omitted extra rows*, not merely the retained fraction, that distinguishes the nontrivial finite-fold curves from the paired limit.
