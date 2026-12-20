# The widely separated odd return switch is globally unique

Let R_j(ε) be the return probability for j increments in {-1,0,1}, with inactivity probability ε and the two other probabilities (1−ε)/2. For odd n,m tending to infinity with m/n→∞, there is **exactly one** interior equality R_n(ε)=R_m(ε), for all sufficiently large lengths in this regime. Its location is ε∼1/(2√(nm)). This strengthens [the separated-scale existence result](https://github.com/eliottcassidy2000/math/blob/2782c0cbce2971ba38c15fdf0ce8c356e1f05daf/research/cauchy-gold32-separated-odd-return-switch-scales.md), which did not settle uniqueness when the ratio diverges.

## Trap every root in one fixed scaled interval

For all large odd j and 0<ε≤1/2, absolute constants give
```
R_j(ε) ≍ min(j ε,1) / √j.
```
Condition on J, the binomial number of inactive steps. The odd J mass is (1−(1−2ε)^j)/2, comparable to min(j ε,1). For J≤3j/4, the ordinary return at the remaining even length is comparable to 1/√j. The omitted probability is O(min(j ε,1)e^(−c j)): the usual binomial exponential tail handles j ε≥1; for j ε<1 use a union bound over the first selected inactive index to factor out j ε and apply the same exponential tail to the remaining binomial. This proves both inequalities uniformly.

Write b=ε√(nm), ρ=√(m/n). The ratio R_n/R_m is thus comparable to ρ·min(b/ρ,1)/min(bρ,1). For b≤1/ρ it is comparable to 1/ρ, and for 1/ρ≤b≤ρ it is comparable to b. For b≥ρ it is comparable to ρ. Consequently there are fixed constants 0<a<1/2<A such that every possible crossing with ε≤1/2 lies in a≤b≤A, and the ratio is below 1 at a and above 1 at A. For ε≥1/2 the Fourier base ε+(1−ε)cosθ is nonnegative throughout, so R_n>R_m at all ε<1.

## Strict monotonicity in the crossing interval

On a≤b≤A, the prior estimates give √(2πm)(R_n−R_m)→2b−1. We show convergence with one derivative, which excludes extra roots even close to the switch.

For the short walk, let h_j be the conditional ordinary return given j inactive moves (zero when j is even, since n is odd). Differentiating the binomial expectation gives n E[h_(J+1)−h_J] with J~Bin(n−1,ε). Uniformly on this interval, nε→0, so the J=0 term is (1+o(1))n·binom(n−1,(n−1)/2)/2^(n−1). The terms with 1≤J≤3n/4 are O(n·n^(−1/2)·nε). Larger J contribute exponentially little. Thus (d/dε)R_n/√n→√(2/π).

For the long walk, differentiate its Fourier integral. On 0≤θ≤π/2 and ε≤1/4, use 1−cosθ=O(θ²) and ε+(1−ε)cosθ≤exp(−cθ²), giving O(m^(−1/2)) after the derivative factor m. On π/2≤θ≤π, put u=π−θ. Where the Fourier base is nonpositive its absolute value is at most (1−2ε)exp(−c u²), uniformly for ε≤1/4. The rest has absolute value at most 1/4. These give
```
|R'_m(ε)| = O(m^(−1/2) + √m exp(−2(m−1)ε)).
```
Dividing by √n gives o(1), since mε=bρ and ρ→∞. The derivative in b of √(2πm)(R_n−R_m) therefore tends uniformly to 2. There is one simple root, and no second global crossing. This is a theorem for the abstract gate model, with no assertion about elliptic rank.
