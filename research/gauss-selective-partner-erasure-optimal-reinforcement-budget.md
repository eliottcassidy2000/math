# Selective flagged erasures: the optimal reinforcement budget is concentrated

[Kaczynski's exact pooling budget](https://github.com/eliottcassidy2000/math/blob/982ae1b5889ef2093ab8d4546ae90ef083f68809/research/reconnection-pooling-exact-information-budget.md) and [Euler's noisy-channel fourth-power extension](https://github.com/eliottcassidy2000/abstract-structures/blob/257b6c2e3964a7b6315d0d8a13341dcb82be99a5/marked-matching-walk/noisy-port-fourth-power-information.md) leave a design question: if we may choose which labels to preserve, is reporting every label with the same probability optimal?

Suppose input label i has probability p_i, and we report that label with probability λ_i and a single erasure flag otherwise. Fix the expected fraction ρ=sum_i p_i λ_i. For the reinforcement score, an optimum can always be chosen with every λ_i either zero or one except possibly a single label. Uniform random retention need not be close to optimal.

**Exact uniform-prior optimum.** If p_i=1/q and qρ=s+η with s integer and 0≤η<1, put n=q−s. For ρ<1 the optimal reinforcement variance factor (before multiplication by binom(k,2)) is
```
s + [η(n−1)/(n−η)]² .
```
At ρ=1 it is q−1. Thus at integer half-budget, revealing a designated half of an even label alphabet preserves q/2 directions exactly, while erasing each draw independently with probability 1/2 preserves only (q−1)/4 in the variance factor. No selective label design is assumed by the uniform-erasure baseline.

## Proof

For a finite observation channel, in whitened input coordinates let M=sum_y v_y v_y^t/P_y, with (v_y)_i=√p_i W(y|i) and P_y=sum_i p_i W(y|i). The constant direction √p has eigenvalue one. The reinforcement variance factor is tr(M²)−1 by the centered singular-value law. For flagged selective erasure this simplifies exactly to
```
M = diag(λ_i) + vv^t/(1−ρ),   v_i=√p_i(1−λ_i).
```
With ρ fixed, M is matrix convex in λ: its diagonal part is affine and the second part is the outer square of an affine vector. For positive semidefinite matrices S≼T, tr(S²)≤tr(T²), since tr((T−S)(T+S))≥0. Also squared Frobenius norm is convex. Hence the objective is convex on the budget polytope, and it has a maximizer at an extreme point. Such a point has at most one coordinate strictly between zero and one: otherwise adjust two fractional coordinates to keep their total weighted cost unchanged. This proves the first claim even for unequal p.

For a uniform prior, by permutation symmetry all extreme points at a given budget have the same spectrum. The s deterministic singleton reports preserve the entire s-dimensional centered space of contrasts between those singletons and their complement. Within the complement of size n, only one label can be partially reported. There is one nontrivial squared singular value there, η(n−1)/(n−η): it is the squared correlation between the indicator of that distinguished input (probability 1/n within the complement) and its report indicator (probability η/n). The remaining directions vanish. Taking squares of the squared singular values proves the formula, including η=0 and n=1.

## Calibration and actual TV are different design objectives

For a centered single-draw calibration score g_i put a_i=p_i(1−λ_i). The exact lost calibration variance per draw is
```
sum a_i g_i² − (sum a_i g_i)²/(1−ρ).
```
The label reveals g completely when present; the only remaining uncertainty is variance within the erased mass. A calibration-optimal design can also be chosen extreme, by concavity of this expression at fixed erased mass. Its erased labels may be chosen consecutively in sorted g, with at most one fractional boundary (equal-valued labels can be ordered to make this statement true). Indeed at a minimum fix the erased mean μ; moving mass from a farther selected value to a nearer available value decreases cost evaluated at fixed μ, and re-centering cannot increase it. So erase the most homogeneous interval rather than reflexively choosing the rule optimized for reinforcement.

For **label-independent** flagged erasure and exchangeable word laws, the full reported TV, not merely the score, equals the binomial average of shorter-word TVs. Condition on the visible erasure pattern, which has the same law under either hypothesis; exchangeability identifies the retained subsequence with a word of its length. This exact identity need not hold for selective erasure, whose flags themselves depend on the input labels.

Archive comparisons: [Moore-route erasure decoding](https://github.com/eliottcassidy2000/math/commit/c638034d3533ade1073d1606a28171b30ca041cf) retains flagged locations; [two-anchor Legendre friezes](https://github.com/eliottcassidy2000/math/commit/2ba93dab07b14a9a816914ff86a5a73d298ff29f) distinguish which observations share a register; [Riesz collision lines](https://github.com/eliottcassidy2000/math/commit/c6e80db5babf57004d105924d0d6eb316a0bc00d) motivate retaining the two-contact statistic. These are exact read-budget statements, not arbitrary-channel TV limits or global arithmetic consequences.
