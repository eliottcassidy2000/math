# The Rule 118 winding mixes exactly above the square-root collision scale

In the [fixed-density and dilute-edge law](https://github.com/eliottcassidy2000/math/blob/fc26af0a64a6456e647c30be65d248497dfb222c/research/littlewood-rule118-clock-fixed-density-and-poisson-edge.md) the windings mix exponentially at interior density and are Poisson modulo 3 when k/sqrt(a) remains bounded, with a monomers and k dominoes. The Fourier proof can be made uniform all the way to the two density edges:

`
max_j |P(W=j mod 3)−1/3| ≤ C exp(−c min(a,k²/a)),
`
with absolute positive constants and a,k≥1. Thus for a→∞, uniform mixing holds if and only if k²/a→∞. No lower bound on the density, or on the monomer fraction, is necessary.

Proof. Write r=k/(k+a) and let ω be a nontrivial cube root of unity. Divide the coefficient bound on the circle |z|=r by the untwisted coefficient binom(k+a−1,a−1). After the factor r^(−k)(1−r)^(-a) cancels, Stirling's inequalities give a denominator at least c(1−r)/sqrt(ar), uniformly a,k≥1. The numerator is bounded by the circle average of G(t)^a, where
`
G(t) = |1+r e^(it)|/(1+r) · (1−r²)/|1−ωr²e^(2it)|.
`
Both factors are at most one.

* If r≤1/2, then G(t)≤1−c r² uniformly. Indeed for |t|≤π/12 the argument of ωe^(2it) stays a fixed distance from zero and the second factor loses at least c r²; outside that arc the first factor loses at least c r. Reserve half of the powers for this contraction. The other half are bounded by the same powers of the first factor, which is ≤exp(−c r t²) on t∈[−π,π]. Integrating gives C exp(−c a r²)/sqrt(ar), with no leftover polynomial loss after division.
* If r≥1/2, the uniform contraction G≤ρ<1 still holds as r→1. Off small neighborhoods of the two solutions of ωe^(2it)=1 the second factor tends uniformly to zero; in those neighborhoods the first factor is uniformly below one. Compactness treats the remaining r values. Keep two powers for integration: the first factor is ≤1 and the second has mean square (1−r²)/(1+r²) by the geometric series, so the numerator is at most C ρ^(a−2)(1−r). Dividing absorbs sqrt(a) into a slightly weaker exponential.

Fourier inversion on the three winding residues proves the bound. For the reverse implication, any sequence for which k²/a does not tend to infinity has a subsequence with k/sqrt(a)→c<∞ and, after refinement, fixed a mod 3. The known Poisson limit has nonzero first Fourier coefficient exp(c²(ω−1)) for every finite c, so that subsequence cannot mix. The boundary where a itself stays fixed is deliberately not part of the if-and-only-if statement.

This is exact for the stationary Rule 118 coding, not a claim for the Rule 30 center or for integer Gilbreath cooling.
