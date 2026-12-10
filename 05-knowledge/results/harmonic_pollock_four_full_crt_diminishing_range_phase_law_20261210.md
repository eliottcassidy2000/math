# Four positive tetrahedra: the full local CRT phase law, including critical boxes

December 10, 2026. This combines the [four-summand retained-difference estimate](pollock_four_tetrahedra_retained_difference_20261210.md), the [growing binary phase theorem](https://github.com/eliottcassidy2000/math/commit/88f9545777b0badd0bfd2c431384648a51c31eaa), and the [content normalization for five summands](harmonic_pollock_five_full_singular_crt_phase_law_20261210.md). Both the fourth short summand and the singular local residues can be kept. The new precaution is that the short summand may be the only p-adic permutation on a critical box: it cannot be silently used to bound the three long sums on intermediate arcs.

Let f(t)=4t³−t, so f(t)/3 is the tetrahedral number of index 2t−1. Take X<N≤2X, any integer R≤X^(1/153), P=X^(1/3)/R and L=P^(4/5). Use fixed smooth weights in the **original** t-scales X^(1/3) for the first three ordered coordinates and RL for the fourth, supported on positive indices. For a residue vector c modulo R let A_c(N) count tuples in that box with these weights. Let μ_N(c) be the product over p^a||R of the limiting law mod p^a of a uniformly chosen four-variable solution to Σ f(t_i)=3N mod p^K. There is a global model count B(N)≍RL up to factors X^±ε, and
    Σ_(X<N≤2X) Σ_(c:μ_N(c)>0) |A_c(N)−B(N)μ_N(c)|²/[B(N)² μ_N(c)]
        ≪_ε X^(59/60+ε)R^(51/20).
Hence for a fixed η<1/153 and R≤X^η, the weighted joint phase law approaches μ_N in total variation for almost all N. If η<1/333, almost every N has a representative in every phase of positive local model mass. The short index is O(RL)=O(X^(4/15) R^(1/5)) throughout. This is not a pointwise four-term theorem.

## Exact phase weights

In a compatible phase let G_i(y)=[f(Ry+c_i)−f(c_i)]/R and M=[3N−Σ f(c_i)]/R. As in the five-variable law factor
    d=∏_(p^a||R) p^min(a,min_i v_p(f′(c_i))).
The phase is excluded if d∤M; otherwise put H_i=G_i/d and M′=M/d. At the primes dividing R either some H_i is a permutation at every depth or all four H_i are unit quadratics mod p with cubic coefficient divisible by p. In the quadratic case, each primitive complete sum at p^j has modulus p^(j/2), by simple critical point lifting. The local density is positive, with σ_(c,p)=1+O(1/p), since the primitive contribution at exponent j is bounded by p^−j. At primes not dividing R the affine transformation is invertible; use the original four-variable density and absolute tail estimate, with target discriminant as in the [pointwise local product](https://github.com/eliottcassidy2000/math/commit/52bff8cbddbd7853a5aa2e6df3825ea255c0ada0). The same weighted tail bound holds uniformly for the box densities after adding the primes of R to the bad-prime list: product size remains polynomial in X.

Counting digits as in the five-term proof gives the local phase factor p^(−3a+b_p) σ_(c,p)/σ_p(N), where b_p=v_p(d); the local count is zero precisely on failure of the two compatibility tests. The full real integral in the original scales has size RL. Substituting t_i=Ry_i+c_i in all four zero modes and β=Rdγ in the frequency gives exactly dR^(−3) times that integral, independent of c after extracting d. Hence the modeled phase count is B_c=B(N)μ_N(c) and, for admissible c,
    B_c ≍_(X^±ε) d L/R²,   B(N) ≍_(X^±ε) RL.
Their sum is B(N) by the CRT probability interpretation.

## Minor and intermediate arcs

Set U=P^(1−δ), V=L^(1−δ), with a small fixed δ later absorbed in ε. Use widths U or V divided by q (R²/d)P³. Completion of the three long factors on the broad arcs and all four on the narrow arcs is as before, since the new nonlinear scales after division by d are unchanged in normalized arc units. The narrow-arc coefficient estimates the common B_c with a relative power saving, by the normalized local and real tails.

The retained quadratic-difference estimate is uniform for these H_i. The long derivative and the largest short difference both scale by the same R²/d, so the shifts still have size O(L³/P²); the divisor arguments only use integer differences whose sizes are polynomial in X. The broad-minor Weyl estimate for each long factor now costs P^(3/4+δ/4+ε) R^(1/2)d^(−1/4). The same Hölder step as in the four-phase proof bounds the squared minor integral by
    O_ε(P^(59/20+ε) L² R^(1/2) d^(−1/4) X^ε).
This can also be read directly from the growing binary estimate by replacing the common leading-coefficient scale R² with R²/d.

For the intervening arcs, do not assume the three long normalized polynomials are individually primitive. For i≤3 let D_i be the part of their content supported on primes of R, truncated at the quadratic coefficient valuation a−b_p. At each of those primes, stripping D_i leaves either a unit-linear permutation or a unit quadratic modulo p; D_i≤R/d. More explicitly, its p-exponent can be taken as min(a,v_p(f′(c_i)))−b_p; at the zero exponent cases for 2 and 3 the unit linear term is immediate. The normalized complete sum at a denominator q is bounded by q^(−1/2+ε) D_i^(1/2), from the primitive bound after stripping common content at each p-power (the old bound at p∤R is unchanged). This is deliberately cruder than using cancellation in all four factors, but enough: with the short factor bounded by L and the three real zero-mode decays, the intervening squared integral is at most
    O_ε(P³ L² (d/R²) (R/d)^3 V^(−1+ε) X^ε).
For q>V this follows by summing q^(−2+ε) after integrating the real decay; for q≤V outside its narrow width the extra decay (1+V/q)^−A gives the same bound. The nonzero completion modes can be discarded with arbitrarily large power accuracy.

## Aggregate over every phase

By Bessel, the squared minor and intervening bounds apply to the sum of squared coefficient errors for each fixed phase vector (on its progression, with M′ injective in N). Dividing by B_c B(N)≍dL²/R up to X^±ε and summing over R⁴ residue vectors gives for the broad-minor contribution
    O_ε(P^(59/20+ε) R^(11/2) X^ε)=O_ε(X^(59/60+ε) R^(51/20)),
using d≥1. The intervening contribution is O_ε(P³R⁶V^(−1+ε)X^ε)=O_ε(X^(11/15+ε)R^(19/5)), smaller throughout the stated range. Relative narrow-arc errors are smaller also, using Σ_c B_c=B(N). Cauchy–Schwarz with the model masses and Markov now give the total variation statement as in the five-variable proof.

A missing admissible phase has unit squared relative error. One may instead sum these relative errors without model weights, using B_c² as denominator; the bound increases by at most R³X^ε because B(N)/B_c≪ R³X^ε. This yields O_ε(X^(59/60+ε)R^(111/20)) targets missing even one admissible vector, proving the smaller threshold. At dyadic R the model is uniform on the compatible fiber. At general R it weights the singular boxes by their actual p-adic populations; omitting them is not required.
