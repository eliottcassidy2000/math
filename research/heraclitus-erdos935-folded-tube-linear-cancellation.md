# The folded tube has no linear boundary correction

This refines the [tube oscillation formula](https://github.com/eliottcassidy2000/math/blob/7db56f1ffb15b956675ff671ff12bdf1745367ce/research/heraclitus-erdos935-even-strip-exact-tube-oscillations.md) and [spatial convergence bound](https://github.com/eliottcassidy2000/math/blob/1a566e4133f944a9b48e6f087719cf5fab3a12be/research/heraclitus-erdos935-folded-tube-spatial-measure.md) for the immediate folded cap model from the #935 discussion. Write n=floor(t), t=log_b(g/(2ε)), λ=b^s and a_N=Aλ^N+r_N for the number of gaps of size g b^(−N). Let β be the largest modulus of a non-Perron root of X^(k+1)−X^k−⋯−1.

**Exact cancellation.** All these secondary roots have modulus <1. Indeed multiplying the characteristic polynomial by X−1 gives X^(k+1)(X−2)+1. On |X|=r with r>1 sufficiently close to 1, r^(k+1)(2−r)>1. Rouché's theorem puts k+1 roots inside that circle. The real root λ>1 is outside for r sufficiently close to 1; the artificial root 1 is inside. A unit-circle solution of the multiplied equation would have |X−2|=1 and hence X=1, which is not a root of the original. Thus every β<β₁<1 gives r_N=O(β₁^N), by partial fractions.

The sum of residual multiplicities is −1+A/(λ−1): evaluate the rational gap generating function minus A/(1−λz) at z=1. This is legitimate because the pole at 1/λ has already been removed and the residual series converges absolutely there. Hence the nominal O(ε) boundary term vanishes *exactly*. More precisely, with P the previously computed log-periodic profile,
```
|K_ε| − (2ε)^(1−s) P({t})
    = Σ_(N>n) r_N (g b^(−N) − 2ε).
```
To derive this, sum Aλ^N on each side of the cutoff; the truncated lower sum contributes −2ε A/(λ−1), and the two exterior endpoints contribute +2ε. Combining these with the full residual sum times 2ε yields zero. This makes the normalized mass error O(ε^θ) for θ=log_b(λ/β₁), uniformly in phase. For the binary Fibonacci cap, r_N is exactly a scalar times (−1/λ)^N, giving the stronger explicit exponent θ=2s>1.

**Sharp binary spatial order.** For θ>1 the two-tube coupling recurrence already proved gives W₁(ν_ε,μ)=O(ε): divide it by ε, leaving coefficients p_i that sum to one. On any branch of the recurrence the radius increases at least by b until reaching a fixed cutoff, so the error contributions O(ε_j^(θ−1)) sum to a constant by the backward geometric bound. This order cannot be improved in the binary Fibonacci case, or in any case with the same upper bound. Test the 1-Lipschitz distance to K, whose μ integral is zero. Each gap longer than 2ε contributes ε² to its integral over K_ε, and there are ≍λ^t such gaps. Dividing by |K_ε|≍ε λ^t gives a lower bound ≳ε. This is a scale law for the folded geometry only.
