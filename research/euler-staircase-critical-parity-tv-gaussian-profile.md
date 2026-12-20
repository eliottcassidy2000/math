# The critical staircase parity register has an exact Gaussian TV profile

The [oscillator threshold](https://github.com/eliottcassidy2000/math/blob/9cde825c16d4182d52337f45c53a9645fee4ea71/research/gilbreath-cauchy-oscillator-sharp-parity-detection-scale.md) gives B=Σd_i²→τ²/(16π²) on either register at t=τ/√(m log m), where d_i is the magnitude of the i-th marginal bias. Its uniform amplitude bound also gives max d_i=O_τ(1/√log m): every amplitude squared is O(√m), by the central-binomial bound (and the inactive ratio is at most one). Write Φ for the standard Gaussian distribution function. The exact limiting total variations are
```
TV(Q_t, fair)  → 2Φ(|τ|/(4π))−1,
TV(Q_t,Q_−t)  → 2Φ(|τ|/(2π))−1.
```
This is the uniform-geodesic, binomial-time experiment, not uniform interval states.

## The joint law is close to the product of its own marginals

More generally let the inclusion kernel be I/2+Δ, with Δ positive semidefinite and ||Δ||≤1/2. Negative semidefinite is handled by complementing all bits. Put d_i=Δ_ii and B=Σd_i². Let P be the Bernoulli product with these same marginals. Against the fair cube U, the Walsh coefficients for Q are det(2Δ_S); those for P are ∏_(i∈S)2d_i. Zero d_i can be discarded since its Δ row is zero. For a subset S put H_S=(Δ_ij/√(d_i d_j))_(i,j∈S), its positive semidefinite correlation matrix.
```
(1−det H_S)² ≤ C Σ_(i<j in S) |H_ij|²
```
for an absolute C. Indeed det H_S∈[0,1]. When ||H_S−I||_F≥1/2 use the trivial bound 1; otherwise every eigenvalue lies within 1/2 of one and the sum of the eigenvalue deviations is zero. The log-determinant Taylor bound gives −log det H_S ≤ C'||H_S−I||_F², hence the estimate.

Parseval and the product weights ∏_(i∈S)4d_i² now bound the squared L²(U) distance of the densities by
```
C exp(4B) Σ_(i<j) d_i d_j |Δ_ij|²
    ≤ C' exp(4B) (max d_i) B.
```
For the last step use 2d_i d_j≤d_i²+d_j² and (Δ²)_ii≤||Δ||d_i. Thus when B stays bounded and max d_i tends to zero, the joint law and the product of its marginals are asymptotically equivalent in TV. The proof keeps the named minors rather than discarding correlation in advance.

## The two Gaussian comparisons

Under the fair cube let Y_i=2X_i−1. The two product likelihoods are ∏(1±2d_i Y_i). When B→b>0 and max d_i→0, their logs jointly converge to (2√b Z−2b,−2√b Z−2b): expand the logarithms with total error O(max d_i·B) and use the bounded-array central limit theorem. Their second moments are uniformly bounded by exp(4B), so the absolute likelihood differences converge in expectation. Gaussian tilting turns the tests into N(2√b,1) versus N(0,1), or N(2√b,1) versus N(−2√b,1). Integrating the densities at their midpoint yields 2Φ(√b)−1 and 2Φ(2√b)−1, respectively. For b=0 both limits follow by the [diagonal bound](https://github.com/eliottcassidy2000/math/blob/687e964ae028bb17998acf3ce8c11030e2911945/research/euler-staircase-parity-uniform-detection-diagonal-test.md). Substituting the oscillator's b proves the claim. No prime adjacency assertion.