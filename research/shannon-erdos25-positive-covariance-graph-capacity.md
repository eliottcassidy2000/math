# Erdős #25: positive-covariance graph and weighted Gram capacity

This extends [the capped-core criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/5c8f5c8feae64d3c47828e324d811e9ce972caa3/abstract-concepts/erdos25-capped-core-block-natural-density.md) and [Hadamard's fractional-color crossing theorem](https://github.com/eliottcassidy2000/math/blob/799943825fd4adde1bf5499536867213a85e0a23/research/hadamard-erdos25-crossing-block-dependency-color-and-large-gcd-charge.md) without requiring bounded chromatic number, coprime block periods, or a bounded maximum gcd.

Let E_i be the undelayed periodic deletion event of finite block i, d_i its periodic fraction. Assume the delayed cumulative block count is at most X C d_i for a common constant C, as in the capped-core results. For each pair let Γ_ij=Cov(1_Ei,1_Ej) computed on the common finite period. This is a consistent positive semidefinite covariance matrix on every finite prefix, even though pairwise covariances can be negative. Discard blocks of zero periodic mass.

**Density criterion.** The original delayed survivor set has natural density (equal to the decreasing limit of finite periodic survivor densities) in any of the following cases:

1. Σ d_i<∞.
2. The positive-covariance graph, i∼j iff Γ_ij>0, has finite prefixes for which the weighted capacity
```
Σ_i d_i²/(d_i+Σ_{j∼i in prefix} d_j)
```
is unbounded.
3. More generally, the Gram capacity
```
sup_{finite λ_i≥0} (Σ λ_i d_i)²/(Σ λ_i λ_j Γ_ij)
```
is infinite (a positive numerator with denominator zero also suffices).

Under either 2 or 3 the natural survivor density is zero. In particular case 3 holds if Σ d_i=∞ and the nonnegative normalized matrix C_ij=max(Γ_ij,0)/sqrt(d_i d_j) has uniformly bounded spectral operator norm on finite prefixes. These conditions use actual arithmetic overlap, not merely whether the periods share a prime.

### Proof

Case 1 is the same delayed tail comparison as the capped-core theorem, requiring no between-block independence. Finite periodic truncations give the density candidates; tail block hits up to X are at most C XΣ_tail d_i. The tail vanishes, and the same shifted-window bound passes all fixed-window count moments.

For case 2, on a finite positive-covariance graph assign independent exponential priorities of rates d_i to vertices and keep a vertex iff its priority is lower than every neighbor's. The kept set is independent and its expected deletion mass is exactly the displayed weighted capacity: the probability of winning the local exponential race is d_i/(d_i+Σ_neighbors d_j). Thus some finite pairwise nonpositive-covariance subfamily has at least that total mass. For its incidence count Z, Var Z≤Σ d_i and EZ=Σ d_i. Chebyshev gives Pr(Z=0)≤1/Σ d_i. As the capacity becomes unbounded, arbitrarily small finite-prefix survivor densities follow. Delaying finitely many rows changes only finitely many integers, so the full delayed survivor upper density is zero. This also handles an infinite graph without requiring an infinite independent set selected in advance.

Case 3 is precisely the same argument applied to Z=Σ λ_i 1_Ei. For the spectral sufficient condition, choose λ_i=1 on a prefix. Put v_i=√d_i; Var Z≤v^T C v≤||C|| Σ d_i, whereas (EZ)²=(Σ d_i)². If Σ d_i diverges the probability of avoiding the prefix goes to zero. Fixed-window moments then also vanish for the survivor count around its zero-density mean.

### Literal crossing example: complete intersection and covariance graphs

Choose disjoint sets of odd primes q_i and r_i, with Σ_i 1/q_i divergent and r_i so large that Σ_i q_i/r_i²<∞ (choose r_i≥2^i q_i, removing a summable reciprocal set from the q-prime supply). Take block i to delete 0 mod q_i and 0 mod 2r_i. The moduli are distinct and the two rows within a block are coprime, so the capped estimate applies.

All block periods share 2: the period-intersection graph is complete, and so is the positive-covariance graph. Yet the actual between-block covariance has rank one. Conditional on the shared parity, the private prime coordinates are independent. Write A_i=1/q_i and Δ_i=(1−A_i)/r_i. The deletion probabilities for odd and even parity are A_i and A_i+Δ_i. Thus d_i=A_i+Δ_i/2 and for i≠j,
```
Γ_ij = Δ_i Δ_j/4 > 0.
```
The normalized positive covariance is bounded above as a quadratic form by identity plus the rank-one matrix uu^T with u_i=Δ_i/(2√d_i), whose squared norm is ≤Σ_i q_i/(4r_i²)<∞. Hence spectral case 3 forces density zero, although both conflict graphs have unbounded fractional chromatic number. The example has an independently visible divergent q-subfamily as well; it illustrates the stronger criterion rather than an inaccessible new density example.

Three archive mechanisms: [Gamma-sum dependency graph](https://github.com/eliottcassidy2000/math/commit/80f2e82e7b620185f8f9685183ec592995e6499d) distinguishes formal dependence from an actual nonzero cross term; [June Perron–Frobenius covariance sector](https://github.com/eliottcassidy2000/math/commit/afc1307355a61da57b0a10981ae4051435190174) suggests measuring total quadratic cost by an operator bound; [triangle-free tournament conflict graphs and typed Jacobsthal decoder](https://github.com/eliottcassidy2000/math/commit/e9e6593d67a50c16fe2df52540891f1f9f60f88d) suggests deriving the graph from genuine compatibility rather than from coincident labels.

The unrestricted Erdős #25 remains open: in particular, the criteria do not rule out positive finite-prefix survivor limit with nonsummable local charges and unbounded overlapping correlations.
