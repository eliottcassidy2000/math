# Random paired fans have Gaussian flux at scale n, not the optimized n^(3/2) scale

Let S be the skew adjacency of any doubly regular tournament of order n, so S1=0 and SSᵗ=nI−J. The [four-port result](https://github.com/eliottcassidy2000/math/blob/10683bac0d444bc1b0a7c55f5d0995b6daac35d2/05-knowledge/results/hadamard_four_port_full_defect_sharp_correction_20261212.md) obtains an optimized n^(3/2) gain by choosing a median split *after* one signed fan is drawn; the [fixed even-port extension](https://github.com/eliottcassidy2000/math/commit/3ce0d6d765d9ae155a56cc5675f126d317530cc0) uses the same adaptive move. Here the test is the nonadaptive uniform distribution on all legal fans with fixed type counts and fixed signed totals.

## 1. Exact paired flux and universal limit

Fix a bounded number r of disjoint fans of sizes k_i with k_i/n→α_i. Fix signed totals x_i=O(1) of the same parity as k_i. Assign all supports uniformly and then assign signs uniformly at those totals. Let X_i be the i-th signed incidence vector, zero outside its fan, and T_ij=X_iᵗ S X_j for i<j. Then
```
(T_ij/n)_{i<j} → jointly independent Gaussians N(0, α_i α_j).
```
A sector with α_i α_j=0 is interpreted as zero. The convergence is uniform over the doubly regular core. More precisely, for fixed test coefficients λ_ij the joint characteristic function differs from that of independent centered Gaussians of variances 4m_i m_j/[n(n−2)] by O_(λ,r,max|x_i|)(n^(−1/2)), where m_i=(k_i−|x_i|)/2. No rate of approach of the k_i/n to α_i is needed in this finite-n formulation.

**Incidence transport.** Assign vertices to paired slots in each fan, plus |x_i| singletons given the required common sign, by a uniform permutation of all ports. The two signs on each pair are opposite with independent fair choice. This yields exactly the uniform model because every signed configuration with the prescribed counts has the same number of slot representations. If W_i has the oriented edge columns e_a−e_b of that matching, the paired contribution to T_ij is ε_iᵗ H_ij ε_j with H_ij=W_iᵗ S W_j. Thus the rectangle is the signed pullback through two actual cut incidences, not a statistic determined by the sizes alone. This is the skew version of the [integral tree-cut inverse](https://github.com/eliottcassidy2000/math/blob/6bc3ba2662f5ccbb54e297fbb7033de3210e2aa2/05-knowledge/results/ramanujan_tree_cut_tiling_product_fibers_median_20261212.md). Since W_iᵗW_i=2I, ||H_ij||op≤2√n, and its entries have absolute value at most four.

For four ordered distinct ports a,b,c,d the squared rectangle has exact mean
```
E (S_ac − S_bc − S_ad + S_bd)^2 = 4n/(n−2).
```
Indeed for fixed a,b, the row difference has total sum zero and squared norm 2n. Its two entries at a,b are both S_ab. On the other n−2 ports it has sum −2S_ab and squared sum 2n−2. Averaging the difference of its values on two distinct sites gives exactly the displayed expression. It follows that E||H_ij||_F²=4n m_i m_j/(n−2). A transposition of two ports in the uniform slot assignment changes only O(n) bounded terms of this norm square. Revealing the assigned ports one at a time and coupling two possible next exposures by a transposition gives a martingale with differences bounded by O(n). Orthogonal martingale increments give L² fluctuation O(n^(3/2)) about that mean. This is small after division by n².

**Gaussian replacement.** Conditional on the assigned slots, write Σ_ij λ_ij ε_iᵗ H_ij ε_j/n as εᵗ B ε, with the off-diagonal blocks λ_ij H_ij/(2n) and their transposes. Here B has zero diagonal, ||B||op=O(n^(−1/2)), bounded Frobenius norm, and squared row norms O(n^(−1)). In replacing each sign with a standard Gaussian, its only contribution conditional on the other coordinates is linear. Taylor-expand exp(i·) through degree two in that variable; moments match to that order, and the sum of the remainders is O(n·n^(−3/2)) by the bounded fourth moments of the hybrid variables and the row-norm bound. For Gaussian input, diagonalization gives a sum of independent β_l(γ_l²−1), because tr B=0. Its characteristic function differs from the centered Gaussian of variance 2Σ_l β_l² by O(Σ_l |β_l|³)=O(n^(−1/2)); this follows by Taylor expanding each factor and using a telescoping product (all characteristic factors have modulus at most one). The variance is Σ_ij λ_ij²||H_ij||_F²/n². Averaging the controlled fluctuations of these energies proves the stated limit. The finitely many unmatched singletons contribute a bounded constant and linear Rademacher terms of L² norm O(√n) before normalization; they do not change the estimate. Tests in arbitrary linear directions give the joint claim.

In the original four-port model there is one + singleton on fan 3. Finite-n cross covariances are exactly zero (in each mixed term some independent sign occurs only once); variances are 4n m_i m_j/(n−2), with an additional 2(n−1)m_i/(n−2) for j=3. The extra term is the squared difference of two entries in a uniform distinct pair from a column off its diagonal, whose entries are balanced ±1.

## 2. Full defect: typical fluctuation versus the rare gain

For a fixed new board D and fixed row-vector types v_i (write V for the matrix of columns v_i), let C=XVᵗ be the old-to-new block. Suppose the regularity condition D1=Vx holds. Then CᵗC=V diag(k)Vᵗ, Cᵗ1=Vx, and the ambient skew-square residual is
```
Q = (ambient skew)^2 + (n+t)I − J
```
for t new vertices. The squared norms of the two principal blocks are fixed by these data. In the cross block SC+CD−J, the individual squared norms and the J inner products are fixed by SSᵗ=nI−J and S1=0. Only the interaction <SC,CD> varies, and it equals −tr(T VᵗDV)=2Σ_(i<j)T_ij (VᵗDV)_ij. Accounting for the two cross blocks and dividing by 32 in the full defect convention gives an *exact* identity
```
E−E[E] = (1/4) Σ_(i<j)(Vᵗ D V)_ij T_ij .
```
The flux has mean zero because the x_i, k_i are fixed and, after averaging supports, each ordered pair of distinct ports is equally likely; the signed core entries sum to zero. In the specific legal four-port board of the source the coefficients after dividing by four are (1,2,0). At k_i=n/3+O(1), therefore, (E−E[E])/n tends to N(0,5/9). In this ensemble no uncontrolled O(n) remainder is being dropped in the normalization.

A fixed positive fraction of the optimizer's scale is exponentially rare. The [Hanson–Wright inequality](https://arxiv.org/abs/1306.2872), applied to the conditional quadratic form on independent paired signs, gives uniformly
```
Pr(|paired flux| ≥ u n) ≤ 2 exp(−c min(u²,u√n)).
```
Here the fixed-weight quadratic form before scaling has Frobenius norm O(n) and operator norm O(√n). Singletons shift the unscaled flux by at most O(n) deterministically. Thus at any fixed positive fraction of n^(3/2) the upper probability is exp(−c n). In the four-port setting the source exhibits one configuration at a sufficiently small fixed negative fraction of that scale; it has probability at least 6^(−n) in the uniform signed-type ensemble. At that threshold the probability is therefore exp(−Θ(n)), not just small by a variance estimate.

This quantifies the distinction between the adaptive witness and the uniformly sampled legal charts. The earlier [congruence-metagraph note](https://github.com/eliottcassidy2000/math/blob/de24642982a06107f1dd277b83b87ecee9ded248/07-reflections/congruence-metagraph-hanlee-floor-and-creative-tournament-structure-for-proofs-opus-20260629.md) emphasized keeping ensembles separate from witnesses; the new bridge is the incidence-pulled skew block whose singular norm bounds force Gaussian replacement. It does not determine the sharp optimizer's leading constant.

[Replay](https://github.com/eliottcassidy2000/math/blob/d5996b717956ccf06f3bd13700fec922e81195db/05-knowledge/results/replays/paired_fan_flux_rectangles_and_defect.mjs) checks 1,069,464 ordered rectangles and 640 legal boards on five exact Paley cores, including the full residual-norm identity. The asymptotic distribution is proved analytically rather than inferred from the replay.
