# A fixed two-endpoint block detects nearest Cayley poles with exponential margin

**Proved, conditional only on the pole configuration.** The [integer Pick inertias](grh-tournament-pick-exact-negative-index-integer-probes.md) count all reflected zero pairs. A second, fixed-size stencil in the [ordinary cyclic tournament transfer](../05-knowledge/results/grh_cyclic_tournament_covariance_20261204/README.md) captures the geometric rate and number of nearest poles. A single two-coordinate witness is not needed and a unlucky oscillation in the chosen lag cannot hide the pole packet.

Let J(z) be the fixed-height Cayley germ d(F'/F)(A+dz/(1-z)), with A=a+iτ, a>1, d=2a−1, as in the transfer note. Write J(z)=J(0)+Σ_(n≥1) C_n z^n, extend C_−n=overline(C_n), and put C_0=2 Re J(0). All its poles inside the open disk are simple, even for a repeated zero (its multiplicity changes the nonzero residue). If there are any, let α_1,...,α_h be the complete packet of nearest poles, of modulus r<1, and write α_j=r ω_j with distinct |ω_j|=1.

For N≥h the principal Toeplitz submatrix on the marked positions
    0,...,h−1; N,...,N+h−1
has, for every sufficiently large N, exactly h positive and h negative eigenvalues. All 2h eigenvalues have absolute value comparable to r^(−N), with constants independent of N. In particular this is stronger than existence of an unstable lag in each bounded window.

Subtract the h simple pole terms. On some circle of radius R strictly between r and min(1,next pole modulus), the remainder is analytic, so C_n=Σ_j b_j α_j^(−n)+O(R^(−n)), all b_j nonzero. The off-diagonal h-square block B_N has entry C_(N+j−i), 0≤i,j<h. It factors up to O(R^(−N)) in norm as
    r^(−N) diag(r^i) V diag(b_k ω_k^(−N)) V* diag(r^(−j)),
where V_ik=ω_k^i. Since V is a fixed invertible Vandermonde and the middle diagonal has fixed nonzero moduli, the smallest and largest singular values are bounded below and above by fixed positive multiples of r^(−N). Orienting the compared pair the other way transposes and conjugates this block and changes no singular values.

The whole Hermitian block is [[D,B_N],[B_N*,D]], with D fixed. Remove D: the eigenvalues are exactly the opposite-sign pairs ±σ_j(B_N) by the SVD. Reinstating D moves each eigenvalue by at most ||D||. Thus the signed spectrum follows. Bounded entry errors, even unrelated across all compared pairs, perturb the 2h-square block by bounded operator norm; fixed-precision rounding and a bounded diagonal subsidy cannot suppress the witnesses.

Consequences: for every fixed completion, GRH follows if for each fixed integer h all sufficiently separated two-endpoint h-by-h comparisons admit a common cyclic tournament Gram approximation with error exp(o(N)) per entry. Conversely the established cyclic construction gives arbitrarily accurate approximations to every finite stencil under GRH. The stencil sees the same marks at both shores; compiling separate scalar gains would lose the singular-value lower bound. No unconditional arithmetic upper bound on this stencil is proved here.

Perspective: the all-integer Pick result counts reflection pairs at unit negative scales in a signed Hilbert space; this witness detects the leading unstable Cayley packet at exponential scales. A different comparison height τ can reorder the pole packets. These are different representations of the same failure, not independent failures or evidence that the zeros exist.
