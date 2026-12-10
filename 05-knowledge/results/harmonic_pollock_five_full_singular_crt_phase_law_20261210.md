# Pollock's joint phase law with the singular odd-prime fibers retained

December 10, 2026. The [dyadic joint phase law](harmonic_pollock_five_joint_dyadic_phase_law_20261210.md) is uniform on compatible residues. The [odd-prime extension for unit derivatives](https://app.slack.com/archives/C0CR5PHT4LR/p1796901202518209) avoids the singular fibers. Factoring the common local content turns every omitted fiber into either an ordinary lifting problem or a nondegenerate quadratic problem. Thus one can keep **all phases and all prime divisors of the modulus**, with the actual local weights, at the same analytic exponent.

Let f(t)=4t³−t, so f(t)/3 is the tetrahedral number with index 2t−1. Use the fixed smooth weight on t/X^(1/3) from the dyadic law. For any integer R≤X^(1/21), let A_c(N) be the weighted ordered five-tuple count in residue vector c modulo R, for X<N≤2X. There is a model q_N(c) on all residue vectors modulo R: independently at each p^a||R, use the distribution of the reduction modulo p^a of a uniform solution of Σ f(t_i)=3N modulo p^K, as K→∞, and then combine by CRT. All these local limits exist. If R≤X^η for fixed η<1/21, the normalized A_c(N) distribution is o(1) in total variation from q_N(c) for almost all N, with a power-saving error and exceptional proportion for fixed slack. This includes multiple simultaneously singular coordinates; in general the model is not uniform.

## The content test and exact local phase weight

First require compatibility Σ f(c_i)≡3N mod R. Set
    G_i(y)=[f(Ry+c_i)−f(c_i)]/R,  M=[3N−Σ f(c_i)]/R.
For p^a||R put b_p=min(a,min_i v_p(f′(c_i))), and put d=∏_(p|R)p^b_p. Then d divides every coefficient of each G_i. If d does not divide M the phase has no solutions. Otherwise write H_i=G_i/d and M′=M/d.

At a prime dividing R with b_p<a, at least one H_i has unit linear coefficient and the rest of its coefficients divisible by p. It is a permutation at all p-power depths, so the transformed local density is 1 and one primitive complete sum kills every nontrivial p-power denominator. This includes p=2 and 3 because f′(c_i)=12c_i²−1 is a unit there.

If b_p=a>0 then p≥5, and all c_i are critical modulo p but nonzero modulo p. Each normalized H_i has a unit quadratic coefficient, and cubic coefficient divisible by p. Its second derivative is a unit throughout, and its first derivative has one simple zero modulo p. The primitive complete sums at modulus p^j have absolute value p^(j/2): for j=1 this is the quadratic Gauss sum, and p-adic stationary phase reduces at higher j to the unique simple critical point, with the same Gaussian absolute value. In particular the absolute p^j singular-series coefficient for the product of five factors is at most p^(−3j/2). The local density σ_(c,p) is therefore 1+O(p^(−3/2)) and uniformly positive there. At primes not dividing R (hence not dividing d) the affine change of variables is invertible, so the original local factor σ_p(N) is unchanged. All complete-sum major tail bounds used in the dyadic proof are consequently uniform also for these normalized phases.

For p^a||R, the local probability of a particular phase from the model is zero if its congruence or content test fails. Otherwise it is exactly
    p^(−4a+b_p) σ_(c,p)/σ_p(N),
where σ_p(N) is the original local density for Σ f(t_i)=3N and σ_(c,p) is the density for Σ H_i=M′. Indeed, in the residue box write t_i=c_i+R y_i locally, using R/p^a as a unit. After removing p^a and then p^b_p, the new equation modulo p^(K−a−b_p) leaves p^(5b_p) free lifts of its five variables in the residual box. The normalized solution density is therefore p^(−4a+b_p) σ_(c,p). Summing these identities over all boxes recovers σ_p(N) and proves existence and normalization of q_N.

The common global main term before partition is J_N ∏_p σ_p(N), where J_N≍X^(2/3) is the original real factor. With H_i in the phase integral, changing variables back to t_i and rescaling the frequency by Rd gives the real factor d R^(−4) J_N. Thus the main term B_c(N) of an admissible phase is exactly q_N(c) times the global main term B(N); inadmissible phases have both B_c=A_c=0. In particular B(N)≍X^(2/3) and every positive B_c is ≍ d X^(2/3)/R⁴, with absolute constants.

## The weighted squared error still has the old exponent

Put P=X^(1/3)/R and U=P^(1−δ), with δ small. For each fixed c use the same smooth Poisson proof with coefficient scale L_c=R²/d and major widths U/(qL_c P³); the normalization of H_i is the same smooth cubic profile. The major coefficient has a relative error O(U^(−1/2+ε)) uniformly, because the normalized local series tail and scaled real cutoff estimates are uniform. On minor arcs the leading-coefficient Weyl argument now gives P^(1+ε)(L_c/U)^(1/4) for each factor. The full eighth moment and the divisor proof are unchanged (all coefficients are still polynomially bounded in X). Thus the per-vector squared minor coefficient sum is
    ≪ P^(7+ε) X^ε R d^(−1/2) U^(−1/2).
Normalize by B_c B(N)≍d P⁴, and sum over all R⁵ residue vectors. Since d≥1, this bounds the total weighted mean-square error
    Σ_N Σ_(c:B_c>0) |A_c−B_c|²/(B_c B(N))
      ≪_ε X^(5/6+ε)R^(7/2).
The major errors are smaller here because Σ_c B_c=B(N). Cauchy–Schwarz with the model masses shows that for each N the unnormalized phase discrepancy Σ_c |A_c−B_c|/B(N) is at most the square root of its displayed weighted error. This also controls the error after normalization by the total count. Markov gives the claimed typical-target law with fixed slack.

For dyadic R all b_p are zero, so q_N is exactly the uniform compatible measure of the previous result. For odd primes the model automatically excludes lifts violating the content test and gives their surviving neighbors the correct enlarged factor p^b_p. This is a distribution statement for typical targets, not a proof of pointwise five-tetrahedron universality.
