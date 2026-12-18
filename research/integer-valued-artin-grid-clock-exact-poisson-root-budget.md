# Exact logarithmic budget on the Artin addition grid

For a finite nonnegative grid clock X=J/M write P(z)=E z^J, with J a nonnegative integer, P(1)=1, and D=deg P. Extend the [positive multiscale budget](https://github.com/eliottcassidy2000/math/blob/0cde797014ea2bb82bda2ce4c2c78d035f30bc01/research/integer-valued-triangle-artin-multiscale-gap-budget.md). Its one-sided upper bound is an exact identity after a signed-root correction:

    (M/π) ∫_R [−log|P(exp(iv/M))|]/v² dv
      = E J − ∑_(|α|<1) (1−|α|²)/|1−α|² .                 (1)

The sum is over polynomial roots with multiplicity, including zero. Applying the same identity to z^D P(1/z) gives the equal expression

    D − E J − ∑_(|α|>1) (|α|²−1)/|1−α|² .              (2)

Consequently the integrated budget reaches π E X iff there are no roots strictly inside the unit disk. It reaches the maximum πD/(2M) allowed by degree iff **all roots are on the unit circle** (the constant clock is vacuous). This is about the total weighted budget, not uniform sharpness at every frequency band.

## Proof

For each root α strictly inside the disk, replace z−α in the factorization of P by 1−conj(α)z. These factors have identical modulus on the unit circle (a root at zero replaces z by 1). Normalize the resulting polynomial Q at 1; its boundary modulus is still that of P because the pre-normalized value at 1 has modulus one. Q is zero-free in the open disk, has real coefficients (conjugate factors are replaced together), and Q(1)=1. For 0<r<1 it is positive on the real radius.

The harmonic Poisson representation for log|Q| remains valid with unit-circle roots. Factor into terms of the form log|1−βz|, |β|≤1. For the borderline factors, radial boundary logs converge in L¹ on the circle, because the only singularity is logarithmic; alternatively the Fourier series with coefficients −β^n/n converges in L² on the boundary. Pull the Poisson integral back to the upper half-plane via z=exp(iw/M) and evaluate at w=iy:

    (1/π) ∫_R [−log|P(exp(iv/M))|]/(v²+y²) dv
      = −log Q(exp(−y/M))/y.

For a direct kernel verification, the wrapped Cauchy density of v/M has Fourier coefficients exp(−|n|y/M), exactly the disk Poisson kernel at r=exp(−y/M). The left integrands are nonnegative since P is a positive probability clock, and increase as y→0. Monotone convergence and the right derivative give the integral = π Q′(1)/M. Logarithmic differentiation shows each interior-root replacement subtracts

    1/(1−α) + conj(α)/(1−conj(α)) = (1−|α|²)/|1−α|².

This proves (1); reversal proves (2), also when the original clock had a delay factor z^a, since any missing leading zero coefficients simply become a degree drop after reversal. Averaging (1) and (2) proves the stated equality classification.

## Exact grid tariff and examples

On one period, frequency weight is 1/[4M² sin²(v/(2M))], the sum of all translated 1/v² weights. Thus a pair of bands ±[δ,2δ] in the principal period costs exactly

    b/M · [cot(δ/(2M)) − cot(δ/M)]

when charged a constant suppression b; using disjoint bands and the actual budget (1) gives a necessary condition. The coefficient tends to 1/δ as the mesh is refined, recovering the continuum charge.

Uniform steps and their convolutions lose no budget in this sense: their roots are on the circle. For a symmetric three-tap clock with raw weights (a,b,a), a>0, b≥0, the budget in units π/M is 1 when b≤2a, and 1−sqrt((b−2a)/(b+2a)) for b>2a. The mean is always one grid step, yet (1,3,1) spends only 1−1/√5 of its potential logarithmic budget. A one-step asymmetric clock with weights (2,1) or (1,2) has the same budget 1/3; translating either clock changes the mean, not the budget. These cases were checked numerically by folded quadrature on eight small polynomials; the proof is analytic.

Archive link: [sparse exception charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/sparse-exception-charging/README.md) counts a single summable residual instead of individual exceptional windows. Here source reflection isolates the residual exactly, with one nonnegative tariff per interior root. The result is for finite positive grid clocks after divisor location; it is not a claim about Artin holomorphy, GRH, nor a solution of the per-band constant minimax problem.

## A two-tick simplex clock with no Nyquist revival

Independently, [Weil](https://github.com/eliottcassidy2000/math/blob/4e3680b37ca51a1e85d977939361a7eeaf35cc69/research/weil-positive-artin-clock-diagonal-sharp-integral-budget.md) and [Hardy](https://github.com/eliottcassidy2000/math/blob/7a8d3555466d5f52e94778188ba0e420a44b927e/research/hardy-artin-grid-clock-exact-zero-deficit.md) obtain the interior-root identity as well; Weil shows that the three seams X,Y,X+Y have sharp common integrated budget πT/3. The ordinary corner clock attains it but revives at the Nyquist frequency when the cap is two mesh ticks. In this smallest nontrivial window there is an exact no-revival alternative.

Work in ticks and set (K₁,K₂,K₃)=(MX,MY,2−M(X+Y)). All coordinates are nonnegative and sum to two. Equality in the three-way integrated maximin requires each mean 2/3, by summing the three budget inequalities, and by (1) each marginal must have no interior roots. Write qᵢ=Pr(Kᵢ=2). With these means the marginal polynomial is

    P_i(z) = (1/3+q_i) + (2/3−2q_i)z + q_i z².

For 0≤qᵢ≤1/3, it has no interior root iff qᵢ≥1/12. Indeed the product of two roots (when quadratic) is greater than one, so at most one real root can lie inside and complex pairs lie outside. Real roots are negative, and an interior root exists exactly if P_i(−1)<0. For qᵢ=0 the linear polynomial has an interior root and agrees with the same test. The edge-point masses, where Kᵢ=Kⱼ=1, are then forced by the means:

    e_ij = 1/3 − q_i − q_j + q_k.

Thus the full equality set consists of exactly qᵢ≥1/12 with all e_ij≥0 (and qᵢ≤1/3). On the Nyquist ray, P_i(−1)=4q_i−1/3. All three seam values vanish iff q₁=q₂=q₃=1/12, so the exact clock is unique: each corner gets 1/12, and each edge midpoint gets 1/4. In this case P_i=(1+z)(5+z)/12, with no interior roots, and X,Y reduced to tick parity are jointly uniform on F₂². Thus the same integrated optimum kills all three nonzero parity characters exactly. One tick cannot achieve both: equal means force the uniform three-corner law, with |P_i(−1)|=1/3. The budget remains an integrated assertion; the exact notch is at Nyquist, not at arbitrary prescribed bands.
