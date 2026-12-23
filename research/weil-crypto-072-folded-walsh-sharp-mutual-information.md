# Exact leading mutual information of folded tournament Walsh rails
Session 072. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000072-pke-from-worst-case-equivalence/README.md) only; independent probability theory. Continues [zero conditional mean but positive rail dependence](https://github.com/eliottcassidy2000/math/commit/f093e3363eadf5ef3d3c98f0517e1b64a0390477).

With the normalized folded multigraded multiplicity law on directional and graph degrees (U,V), number of pair labels m, epsilon optional central color, put rho=2^(−2m−epsilon), M=binom(m,2). **The mutual information satisfies**
I(U;V)∼128 rho² nats = (128/log 2)·2^(−4m−2epsilon) bits.
This is a sharp quantitative information measure for a named symmetry register even though E[V|U]=M/2 exactly. The marginals' much larger deviations cancel from this joint quantity.

## Exact Krawtchouk norm of the transposition
Let B be Bin(M,1/2). Let D,Q be the signed first-difference and unsigned pair-sharing measures from 071, and r=m−2. On the uniform M-bit cube, D is the conditional degree read of the product of a sign on one bit and r disjoint pair-equality densities (1+chi_i chi_j); Q has just those r equality factors and no single sign. All remaining bits free. Define K_j(u) as the sum of every degree-j Walsh monomial evaluated at a string of weight u. Uniform conditioning gives each monomial K_j(u)/binom(M,j), and E_B K_i K_j=delta_ij binom(M,j), directly by cube orthogonality.

Consequently the projected densities d=D/B and q=Q/B are exactly
d=Σ_(j=0)^r binom(r,j) K_(2j+1)/binom(M,2j+1),
q−1=Σ_(j=1)^r binom(r,j) K_(2j)/binom(M,2j).
Their squared L2(B) norms are sums of the squared binomial coefficients divided by the corresponding binom(M,2j+1) or binom(M,2j). Successive term ratios are O(m^-2) uniformly through r, by the factorial ratios (r−j)/(j+1) and (2j+2)(2j+1)/[(M−2j)(M−2j−1)] (or the one-step shifted versions). Thus
||d||²∼1/M, ||q−1||²∼r²/binom(M,2).

The joint density relative B⊗B equals 1+W d⊗q+R, with W=8M rho, from the exact transposition count. The orthogonal interaction projection (subtract each single-coordinate conditional expectation, then add overall mean) of the transposition term is W d⊗(q−1). Its squared norm is
W²(1/M)r²/binom(M,2) ∼256 rho².

## Control of nontransposition terms in L2 and L3
For a permutation of support s, the signed orbit density on the full cube is a product of equality/signed-equality factors supported on at most h≤sm affected edge bits on each rail. Each factor is a sum of Walsh monomials with coefficient 1: even subsets for a positive orbit, odd for a negative orbit. Fixed positive singleton factors are just 1; a swapped singleton uses its single sign. Thus after projecting to degree, every degree-j coefficient count is bounded by binom(h,j), and its squared norm contribution by binom(h,j)^2/binom(M,j). If h≤M/2, their sum is ≤exp(h²/(M−h)), using binom(h,j)≤h^j/j! and binom(M,j)≥(M−h)^j/j!. For L3 we can use L4 and the usual cube hypercontractive inequality ||f_j||4≤3^(j/2)||f_j||2, e.g. [Blais and Tan's entropy proof](https://theoryofcomputing.org/articles/v009a029/). Summing over j and Cauchy–Schwarz with geometric weights bounds the L3 norm by sqrt(2) exp(3h²/(M−h)). Both rails therefore have product norm exp(O(s²)).

The unnormalized relative weight is at most 2^(−s(2m−s−2)/2), from the moved-edge orbit bound. For s≤m/1000, the explicit above exponents make exp(O(s²)) negligible compared with this linear-in-sm loss; summing m^s choices over s≥3 yields exponentially smaller than rho (even after any fixed polynomial factor). For larger s, use the raw full-cube density norm and contraction under conditioning: if orbit loss is L, raw L3 norm is 2^(2L/3), because absolute density is 2^L on a fraction 2^(-L) of assignments. Weighted by 2^(-L) this is ≤2^(-L/3). Edge loss is Omega(m²), and the number of permutations is at most m!, so these terms are exponentially smaller again. Optional colors contribute only their nonnegative additional orbit loss after marginalization. The same arguments cover L2 by monotonicity. Normalizing the total joint law modifies it by an exponentially small correction because transpositions have zero mass. We obtain ||R||_2,||R||_3=o(rho m^(-C)) for every fixed C, and the entire perturbation of 1 has L3=O(m² rho).

## Entropy expansion without losing the cancellation
For any density 1+delta≥0 with mean1, Taylor's inequality
|(1+delta)log(1+delta)−delta−delta²/2|≤C|delta|³
holds globally for delta≥−1 (at delta=−1 take the continuous value). Hence KL from the reference product B⊗B is one half the squared L2 perturbation plus O(m^6 rho³)=o(rho²). The same holds for each marginal by conditioning contraction. The exact identity
I(U;V)=KL(P||B⊗B)−KL(P_U||B)−KL(P_V||B)
then cancels the single-rail effects. Orthogonal projection implies the difference of the three squared norms equals the squared pure interaction norm, not a difference of uncontrolled asymptotics. By the transposition calculation this is ∼256rho². Division by two proves the asserted nats and bits formulas.

Roots: [folded binary matrix](https://github.com/eliottcassidy2000/math/blob/main/research/self-converse-tournament-folded-binary-matrix-and-ratio-max.md), [three TV clocks](https://github.com/eliottcassidy2000/math/commit/12b5c36791fea6926b2b3eb824d67e263514ceca), [exact zero conditional mean](https://github.com/eliottcassidy2000/math/commit/f093e3363eadf5ef3d3c98f0517e1b64a0390477). The peer's shared-prime positive coupling, the user's arithmetic tensor geometry communication-budget theme, and the Krawtchouk/Pascal address dictionary all meet here in a rigorous information budget. This is an information result on the weighted folded spectral population, not a computational lower bound for an unrelated open conjecture.
