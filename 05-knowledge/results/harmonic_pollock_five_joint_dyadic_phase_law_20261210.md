# Five positive tetrahedra: a joint law for all compatible dyadic phases

December 10, 2026. The [growing common-phase theorem](pollock_five_growing_dyadic_phase_20261210.md) gives almost-all representations in one distinguished residue vector. At the same exponent there is a joint interpolation law: for almost all targets the distribution of **all five labeled residues together** is close to uniform on the 2-adically compatible vectors. The singular integral and singular series are exactly the same for these vectors once the cutoff is placed on the original indices, not on shifted progression parameters.

Put f(t)=4t³−t, so f(t)/3 is the positive tetrahedral number of index 2t−1 for integer t≥1. Let X<N≤2X, Z=X^(1/3), and choose once and for all a smooth nonnegative weight w supported inside (0,1) and equal to one near the diagonal real solutions. For a dyadic R≤X^(1/21), denote by C_N the ordered vectors c=(c₁,…,c₅) mod R such that Σ f(c_i)≡3N mod R. The polynomial f is a permutation of Z/R, as f′ is odd and f mod 2 is the identity, so |C_N|=R⁴.

For c∈C_N write A_c(N) for the weighted count of ordered representations by t_i≡c_i mod R, weighting a tuple by ∏ w(t_i/Z). There exists a common main term B_N comparable to X^(2/3)/R⁴, independently of c, such that for ε>0,
    Σ_(X<N≤2X) (1/R⁴) Σ_(c∈C_N) |A_c(N)/B_N−1|²
      ≪_ε X^(5/6+ε) R^(7/2).
Consequently if R≤X^η for fixed η<1/21, all but o(X) targets have normalized weighted ordered phase distribution converging in total variation to uniform on C_N, with power-saving error and exceptional proportion if slack is fixed. The same conclusions hold simultaneously for all smaller nested dyadic moduli, by marginalization. This is an almost-all statement about weighted presentations; it does not settle five-term pointwise coverage.

## Exact common main term across the phase vectors

For a fixed c write t_i=Ry_i+c_i with 0≤c_i<R, P=Z/R, and
    G_i(y)=[f(Ry+c_i)−f(c_i)]/R,   M=[3N−Σ f(c_i)]/R.
Use S_i(α)=Σ_y w((Ry+c_i)/Z)e(α G_i(y)). The cubic leading coefficient is 4R² for every i, and the shifts c_i/Z do not alter any uniform smooth cutoff estimates. The desired count is the M-th coefficient of ∏ S_i.

At every odd prime, the affine coordinate changes y_i↦Ry_i+c_i are bijective modulo all prime powers. The congruence ΣG_i=M becomes Σ f(t_i)=3N after multiplying by the unit R. The odd local factors therefore depend on N but not c. At 2 each G_i is a permutation at every depth: it reduces to y modulo 2 and has odd derivative. Thus the 2-adic factor for the transformed equation is 1 for every compatible vector. The established local factor lower bound and the absolute major coefficient tail from the common-phase proof apply, either by these bijections or by the identical uniform complete-sum bounds for the five factors.

For the zero-mode real integral, make the substitution t=Ry+c_i in each factor. The i-th integral becomes
    R^(−1) e(−β f(c_i)/R) ∫ w(t/Z)e(β f(t)/R) dt.
After multiplying the five factors and e(−βM), the phase outside these integrals is e(−3Nβ/R). Setting γ=β/R shows the full real factor is exactly R^(−4) times the common integral with the original polynomial f and target 3N. Its scale is Z² by the same uniform diagonal-solution argument as before. Thus the product of the common local and real factors gives B_N≍P²/R², independent of c.

## Averaged error over the entire compatible fiber

Take U=P^(1−δ) for a small δ>0 and the same major arcs q≤U, |β|≤U/(qR²P³) as in the growing common-phase proof. The progression Poisson argument for each shifted cutoff is uniform in c_i. Independent factor errors are harmless by replacing factors in succession, and the common real and series tails give relative error O(U^(−1/2+ε)) for the major coefficient. Thus its contribution to the displayed squared average is negligible within the stated bound.

On the minor arcs each S_i satisfies the same cubic bound P^(1+ε)(R²/U)^(1/4); the full eighth moment for each is O(P^(5+ε)X^ε) by the uniform divisor argument. In Bessel's inequality for ∏ S_i, use the minor supremum on one factor squared and Hölder on the remaining four factors squared. This gives
    Σ_M |minor coefficient at M|² ≪ P^(7+ε) X^ε R U^(−1/2)
for each fixed vector c. The map from N with that c to M is injective. Divide by the squared common lower bound P⁴/R⁴, sum over all R⁵ vectors, and divide by R⁴, the size of each compatible fiber. The result is
    ≪ P^(3+ε) X^ε R⁶ U^(−1/2) ≪ X^(5/6+ε) R^(7/2),
with δ and the internal losses chosen small in terms of ε. Notice that averaging the joint law costs no extra power of R over the one common phase: the R⁵ possible labels are divided by the R⁴ labels allowed for each target.

For each N, the mean absolute relative error over C_N is bounded by the square root of its mean square. If that mean square is o(1), the total weighted representation count is (1+o(1))R⁴ B_N, and normalizing cannot change the uniform phase law by more than O(the square-root error) in total variation. Markov gives the asserted typical-N conclusion. For a smaller dyadic r|R, every compatible vector mod r lifts to exactly (R/r)⁴ compatible vectors mod R by choosing four lifts and solving the fifth with the permutation f. Thus uniform fibers marginalize exactly. The same argument applies if repeated indices are discarded for typical N: over the whole interval there are at most O(Z⁴) ordered tuples with a repeated index, while a typical total count is ≍Z² per target.

## A prescribed relative pattern, or every pattern at a smaller modulus

For fixed offsets δ_i mod R with δ₁=0, there is exactly one c such that c_i=c+δ_i is compatible: Σ f(c+δ_i) is an odd-derivative permutation modulo R (its reduction modulo 2 has slope 5=1). Run the same per-vector bound only over the R actual vectors in this relative pattern. All but O(X^(5/6+ε)R^(7/2)) targets admit a tuple in it, uniformly in arbitrary offsets, recovering the all-equal phase when every δ_i=0. If the goal is *every* compatible vector for a typical target, omit the factor R^(−4) in the squared error sum. An unrepresented phase contributes a relative error of exactly one, so at most O(X^(5/6+ε)R^(15/2)) targets can miss even one compatible pattern. This yields simultaneous coverage when R≤X^η with η<1/45.
