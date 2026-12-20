# A cutoff profile for long parity cycles

The [fixed-cycle parity law](https://github.com/eliottcassidy2000/math/blob/f43c38ee88d4bc0412feb2bc6d4da1c12b2374db/research/gilbreath-cycle-parity-mixing-hexagon-versus-full-three-chart.md) gives the leading late-time term at fixed length. There is also an exact **joint length–time limit**, with a Gaussian-mixture profile rather than a single Gaussian.

On a cycle with L edges let the independent edge-bit biases be η_i, and observe their binary boundary on the vertices. Its reference measure is uniform on even vertex masks. Put τ=∑η_i². If L→∞, max_i|η_i|→0, and τ→t∈(0,∞), then the total variation distance tends to
```
(1/2) E | exp(−t/2) cosh(√t Z) − 1 |,      Z standard normal.
```
Equivalently, it is the distance from N(0,1) to the equal mixture of N(√t,1) and N(−√t,1). Put r=arcosh(exp(t/2))/√t; the profile equals
```
Φ̄(r−√t)+Φ̄(r+√t)−2Φ̄(r).
```
If τ→∞, total variation tends to one. If τ→0, it tends to zero. More sharply, in the latter regime under max η_i²/τ→0 it is asymptotic to τ/√(2πe).

For homogeneous motif bias λ per round, τ=L|λ|^(2k). The cutoff is therefore at k=(log L)/(2 log(1/|λ|)), in a bounded number of rounds, with this profile along subsequences respecting integer round times. The restricted hexagon has λ=−1/3; the full three-name chart has λ=−1/27. The full chart reaches the same cutoff three times faster in round count. Mixed cycles obey the same profile with the actual sum of squared biases.

## Proof

Use independent fair signs ε_i on edge representatives. Each vertex mask has the two representatives ε and −ε, so its likelihood ratio is
```
D = [∏(1+η_i ε_i) + ∏(1−η_i ε_i)]/2.
```
It is even under global sign, so total variation is half its mean absolute deviation over all fair edge signs. For bounded τ and vanishing maximum bias, the log-products are ±∑η_i ε_i−τ/2+O(τ max|η_i|); a bounded-increment triangular-array CLT gives the normal limit for the signed sum. The exact second moment
```
E D² = [∏(1+η_i²)+∏(1−η_i²)]/2
```
is bounded and tends to cosh(t). This supplies the uniform integrability needed for total variation convergence. The tail formula follows by splitting where the limiting likelihood exceeds one.

If τ grows without bound, the boundary still permits the test |∑η_i ε_i|>τ/2, since the representative sign is irrelevant. Under the fair reference the signed sum has mean zero and variance τ. Under the biased product it has mean τ and variance at most τ. Chebyshev separates the laws. If τ→0, the exact second moment gives convergence to one in L².

For the sharper small-τ result, the degree-two part of D−1 is [(∑η_i ε_i)²−τ]/2. Distinct sign monomials are orthogonal. The squared L² norm of all remaining even degrees is at most ∑_(j≥4) τ^j/j!, so they cost O(τ²) in mean absolute deviation. Once divided by √τ, the signed Rademacher sum converges to N(0,1) when max η_i²/τ→0. Its fourth moments are uniformly bounded; therefore the normalized quadratic part gives TV∼(τ/4)E|Z²−1|=τ/√(2πe).

This uses [corrected full-chart and hexagon biases](https://github.com/eliottcassidy2000/math/blob/82268dfb750ca11678cd4a8ad22a5b994bec66a1/research/euler-permutation-parity-hexagon-masking-law.md) and echoes the need to keep the [empirical clock separate from physical ticks](https://github.com/eliottcassidy2000/math/blob/9a9ceb5711f32b416d0ff3db17b5ed68a782627b/research/cauchy-gilbreath-cap-hazard-left-edge-empirical-clock.md). It is a model of CRT repair parity, not prime adjacency or progress on the prime-2 wall.
