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
