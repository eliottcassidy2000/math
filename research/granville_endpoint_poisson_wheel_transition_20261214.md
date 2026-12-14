# The endpoint transition is Poisson after forgetting the old wheel class

**Granville independent-retention model, not actual primes.** This fills the logarithmic transition between the two sides of [Hadamard's half-exponent cutoff](https://github.com/eliottcassidy2000/math/commit/642cc18b717d85bee44b998c46f389b6587c5a51). It also separates the unmarked read from [Ramanujan's joint wheel-class read](https://github.com/eliottcassidy2000/math/commit/64d6c32b77de35848e476d537412ffa54cb53d63).

Let n be the rank of the selected endpoint, let t be its deterministic expected-count location, and set
```
σ = sqrt(n) log n,     z = A(t),     d = ∏_{3≤p≤z}(1−1/p).
```
Here d is the density among odd integers of survivors of the odd wheel. For a power of two M≥2, set λ_n=σd/M. If λ_n→λ∈(0,∞), the TV distance from the uniform law on the odd residues mod M tends to
```
F(λ) = 1/2 E | λ^(-1) ∫ φ(x) Π_λ(dx) − 1 |,
```
where φ is the standard normal density and Π_λ is a homogeneous Poisson point process on the real line of intensity λ. The limits are 0 if λ_n→∞ and 1 if λ_n→0. In particular the unmarked transition is at modulus √n log n / log log n up to constant factors, not at the bare spatial standard deviation √n log n. For a conditional dyadic increment after exposing the preceding endpoint, use n/2 for the remaining success variance and actual μ-increment location t; the same proof works uniformly for exposed starting sites with expected count between n/3 and 2n/3. This last uniformity statement is about the new conditional expected-count location, not the old deterministic t.

## From the order statistic to a weighted sieve count

In the [model definition](https://arxiv.org/html/2612.17568v1#S1.SS3), each surviving integer x has retention parameter p_x=1/(ρ(x) log x), with ρ(x) the density of all survivors in its wheel block. Write ρ=d/2 in the block containing t. The survivor counting discrepancy in any subinterval of a block is O(Q), just by splitting into full wheel periods; Q=n^{o(1)} on the relevant blocks, from log Q=O(A(x)) and t asymptotic to n log n. Partial summation shows that the expected count increment on |x−t|≤Bσ is (x−t)/log n + o(√n), uniformly for fixed B. The preceding expected total is n+O(1) at t by definition. The Bernoulli variance is n(1+o(1)): the sum of squared parameters is o(n), using p_x→0 and discarding any fixed initial segment. Conditional on an exposed earlier success, only the remaining independent Bernoulli variables enter, and the same argument uses their number of required successes. The estimate t∼n log n follows from full-block counting plus partial summation (equivalently the model paper's property F4).

For each survivor x= t + vσ, |v|≤B, its endpoint probability is p_x times the probability that the preceding success count equals the target rank. Uniformly in this window the latter is (φ(v)+o(1))/√n by the Bernoulli local limit estimate. One elementary proof uses Fourier inversion: the modulus is bounded by exp(−2V sin²(θ/2)), V the variance; on θ=u/√V the centered characteristic function tends to exp(−u²/2) with log-error O(|u|³/√V) on bounded u, since the sum of absolute third moments is O(V). Dominated convergence proves the uniform estimate, even for the moving target. The mass outside Bσ is O(B^−2) by Chernoff or Chebyshev on the two endpoint counts.

If the central window crosses a block boundary, A increases by o(1) between adjacent large dyadic blocks, so the wheels differ by at most one prime near z. Freezing the sieve to the wheel at t changes mass at most O_B(1/(zρ)+1/(σρ))=o(1): the only added/removed sites lie among the multiples of that prime, each weighted O(1/(σρ)). On the remaining sites the relative change of p_x from the added prime is O(1/z). No approximation of prime gaps is used.

For a uniformly random odd residue R mod M, represent it by the unique odd integer in [t,t+M) with that residue. Put its lifts R+jM on the scaled line (R+jM−t)/σ and retain those surviving the frozen deterministic wheel. The likelihood ratio relative to uniform R, truncated to |v|≤B, differs in mean absolute value by o(1) from
```
      λ_n^(-1) Σ_{|v|≤B, survivor at R+jM} φ(v).
```
Indeed the individual site error is o(1)/(σρ), and the central window contains O_B(σρ+Q) survivors. The factor M/2 in the likelihood ratio cancels with ρ=d/2.

## Why the retained lifts have a Poisson critical law

For fixed finite disjoint target intervals in scaled v-coordinates, their index-j sets contain about their lengths times K=σ/M sites. Moving the fractional displacement (R−t)/σ, which is O(1/K), changes only O(1) candidate indices per boundary. These contribute in expectation O(d+Q/M) for each such index, hence can be discarded. In the critical regime K∼λ/d is comparable to log z and tends to infinity.

For r fixed, distinct offsets j_1,...,j_r give a joint survivor probability
```
       ∏_{3≤p≤z} (1−ν_p(j_1,...,j_r)/p) + O(Q/M),
```
where ν_p counts the distinct j_i mod p. This follows because M is a power of two, so it is invertible mod every odd p, and uniform R among the M/2 consecutive odd representatives is uniform mod the odd wheel up to O(Q/M) TV. The error stays o(1) after summing O_B(K^r) tuples.

Here is the short averaged-singular-series proof needed for mixed moments. Divide the product by d^r. Truncate at y=(log K)/4. For p>y dividing no pair differences the factors are 1+O_r(p^−2); the exceptional primes have sum of reciprocals O_r(log K/(y log y))=o(1) because their product divides a nonzero product of O_r(1) differences of size O_B(K). All factors at p>y are positive for large K. Thus the tail is 1+o(1) uniformly for distinct tuples, including zero small factors by handling them separately. The small odd wheel up to y is K^(1/4+o(1)). Independently taking each j_i uniformly from its target interval makes each small-wheel residue uniform up to O(K^(−3/4+o(1))) TV. The truncated normalized product is bounded by O_r((log y)^r), and the repeated-tuple contribution is O_r((log y)^r/K), so removing repeated tuples is harmless. For independent uniform columns, CRT gives expectation exactly one: at each prime, after conditioning on one uniformly tested center, the r independent residues all miss its forbidden residue with probability (1−1/p)^r. This proves the required average uniformly for fixed interval lengths. Hence every mixed factorial moment tends to the one for independent Poisson counts of intensity λ. Poisson moment determinacy and tightness give convergence on each fixed compact window.

Approximate φ by step functions on that window; the expected counting measures converge too. The second-moment bound from the same calculation supplies uniform integrability in the absolute-value TV formula. Finally let B→∞; the discarded Gaussian/endpoint mass tends to zero. This gives F(λ).

If λ_n→0, a Bσ window contains O_B(σρ+Q) survivors, hence its residue image has uniform mass O_B(λ_n+Q/M)=o(1) while the endpoint gives it 1−O(B^−2). For λ_n→∞, use monotonicity of TV under reducing a power-of-two modulus and compare to a larger power of two at any prescribed large bounded λ, within a factor of two. The displayed limit and Var(λ^−1∫φ dΠ_λ)=1/(2√π λ) make the comparison tend to zero.

## Why preserving the old wheel class shifts the cutoff

Away from block boundaries, condition additionally on one old wheel unit. Its endpoints are a progression with step Q; the local-limit weights now live on that progression and the marked dyadic cycle has M/2 slots. Its period measured in physical units is QM/2. If QM/(2σ)→a in (0,∞), a Riemann sum gives marked TV equal in the limit to 1/2 ∫_0^1 |a Σ_{j∈Z}φ(a(j+x))−1| dx, independent of its translated origin. This is deterministic Gaussian wrapping, at the smaller M scale σ/Q. The restriction here is that the count center has distance much larger than σ to block boundaries. Averaging out the label is essential to the different Poisson transition above.

## Lateral archive controls

- [Audited Petersen × triangle boundary](https://github.com/eliottcassidy2000/math/commit/dc78b938ba5d7db9562a9e95a8018b49fb8c3ebd): a labelled local product can miss an obstruction that survives on a global boundary. Here unmarked and marked laws are computed separately, not inferred from each other.
- [Graceful tree A/D incidence clutch](https://github.com/eliottcassidy2000/math/commit/6460062240cb5b4d43f52e2caf947a0455befb84): an integral coordinate change reveals which discriminant walls retain information. Here CRT is the coordinate change, and the odd wheel is the mark.
- [Torus lift and safe-measure regularity](https://github.com/eliottcassidy2000/math/commit/f4bcb3b1b227b9559828c61ec870319e8d7fbb1c): the old comparison keeps the averaged measure separate from a jagged extremum. Here the TV observable is the average of absolute likelihood deviation, not the pointwise maximum residue mass. No claim from that archive is needed for the proof.
