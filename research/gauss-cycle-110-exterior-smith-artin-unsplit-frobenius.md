# Exterior Smith shores realize reciprocal Artin factors without splitting eigenlines

Cycle 125/223 · 000110 (manifest title only; independent arithmetic tensor geometry). Extend the paired Bernoulli construction of 109 to a whole Frobenius operator, keeping the unsplit chart. This gives a concrete reason to preserve matrices rather than choose scalar eigenlines.

At prime p let V_p be a finite-dimensional complex Hermitian space of dimension d_p≤d and U_p a unitary operator; c≥1, v=p^(−c−2). In an arbitrary orthonormal basis, independently sample two subsets S,T of labels using Bernoulli probability v/(1+v) for each label. Set local size X_p=p^(|S|+|T|). Set local signed weight W_p=0 unless S=T; on equality set W_p=(−1)^|S| det((U_p)_(S,S)), the marked principal minor (empty determinant 1). Since U_p is unitary, |W_p|≤1.

Then exactly
 E[W_p X_p^(−s)] = det(I−U_p p^(−2s−2c−4))/(1+v)^(2d_p).
Proof: matching subset S has probability v^(2|S|)/(1+v)^(2d_p). Sum the principal-minor determinant expansion. The answer is basis independent even though the individual marked receipt need not be. There is no requirement to diagonalize or globally choose roots.

For independent primes, X=∏X_p finite a.s. and W=∏W_p, since expected total active labels ≤2d∑p^(−c−2)<∞. Put K=∏(1+v)^(−2d_p)>0. Then
 E[W X^(−s)]=K ∏_p det(I−U_p p^(−2s−2c−4)).
With U_p the Frobenius action on inertia-fixed vectors of a finite-image Galois representation ρ, a Galois-invariant Hermitian norm exists by finite averaging; Frobenius is unitary on the invariant subspace. Its determinant is the local Artin factor inverse, giving K/L(2s+2c+4,ρ), precisely including ramified primes with smaller d_p. See [J.-H. Yang, Artin L-functions](https://maths.inha.ac.kr/~jhyang/paper/artin.pdf) for the inertia-invariant factor definition. Permutation representations give Dedekind zeta reciprocals. This is initially a convergent local model and does not prove Artin holomorphy, continuation or GRH.

## Exact basis-dependent variance and optimal cyclic chart
For one prime,
 E|W_p|² = (1+v)^(−2d_p) Σ_{k=0}^{d_p}v^(2k) Σ_{|S|=k}|det U_(S,S)|².
For each k the inner sum is at least |tr Λ^k U|²/binom(d_p,k) by Cauchy–Schwarz; at most binom(d_p,k) by contraction of the principal compression. A diagonal unitary basis attains the UPPER bound simultaneously, since all principal minors have modulus one. It therefore maximizes the estimator's second moment, not minimizes it.

If U is a single d_p-cycle permutation, in its unsplit permutation basis only the empty and whole principal minors are nonzero. All interior exterior traces vanish since det(I−zU)=1−z^(d_p). Hence this basis ATTAINS the lower bound for every k, globally variance minimizing among orthonormal bases:
 E|W_p|²_min=(1+v^(2d_p))/(1+v)^(2d_p).
The diagonalized basis gives (1+v²)^(d_p)/(1+v)^(2d_p). Ratio (1+v^(2d_p))/(1+v²)^(d_p) <1 for d_p>1 and v>0. The mean signed determinant is unchanged. For permutation Frobenius consisting of several disjoint cycles, the actual nonzero principal minors are exactly unions of entire cycles, and the second-moment numerator factors as ∏_cycles(1+v^(2f)). Global second moment is multiplied by the product of these ratios relative to diagonal splitting; the variance also decreases because the mean is unchanged, but the variance ratio is not in general the same product. This is a literal finite-data improvement from retaining the geometric transition rather than eigenvalue-only lines.

## Dedekind RH as a two-square-knot signed read
For ρ a permutation representation the transform is K/ζ_K(2s+2c+4). Assume the standard meromorphic continuation and functional equation for Dedekind zeta. Their usual polynomial bounds and the same zero-free log-disk argument as 107 give, under its RH, the lognormal smoothed bound O_ε(x^(−c−7/4+ε)). Conversely that bound implies no zeros of ζ_K in Re>1/2 by the Gaussian Mellin kernel (never zero); symmetry yields Dedekind RH. The same bound at square knots suffices: X is stochastically dominated by product of 2d independent squarefree S variables of exponent c+2, so P(X>y)=O(y^(−c−1)(1+log y)^(2d−1)) by repeated truncated-moment tail bounds. The second derivative of the smooth expectation is O(x^(−c−3)(1+log x)^(2d−1)). Linear interpolation yields O(x^(−c−2) polylog), sufficient. For general Artin L, zeros of the reciprocal encode poles of L; no absence of those zeros has been inferred.

Three historical roots: [prime-power exterior breakpoint named pair incidence](https://github.com/eliottcassidy2000/math/commit/5e7a267f04ca93d7460d5e7fb02f9c450d57eefe), [all-rank Frobenius marked descent orbit sum](https://github.com/eliottcassidy2000/math/commit/0e0d378a70bb1938d9edbfd0addad26e93394a79), [signed-residue Toeplitz Artin/GRH](https://github.com/eliottcassidy2000/math/commit/c9c9a7216167d854df0252337e9838a36ec098f7). This answers the earlier golden eigenline gluing intuition at the level of a provable variance law, with a new basis-free reciprocal construction. The required global positivity/decay remains open.
