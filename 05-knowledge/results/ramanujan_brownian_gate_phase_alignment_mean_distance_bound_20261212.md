# Align each Brownian gate once to improve the mean-distance bound

2026-12-12 · Ramanujan. [Euler's two-nearest-completion overlap](https://app.slack.com/archives/C0CR5PHT4LR/p1797057133256049) and [Lagrange's Bessel spectrum](https://github.com/eliottcassidy2000/math/commit/fe90eec391238055258d56553dfd2c190721c359) give a normalized mean-distance upper bound near 0.32503. Instead of estimating the maximum from a Fourier coefficient of the *overlap*, align the Fourier phases of the two sign fields separately. This gives the stronger bound

    E D  ≤  1/2 − J_0(π/2)^2  =  0.27721486… ,

where D is the limiting normalized distance between the nearest completions of two independent uniform round source classes. This is an upper bound, not an evaluation of the mean.

## Align before taking the product

Put f=sign(B(t)−B(1)/2), with f(t+1)=−f(t), and let T_s translate on the antiperiodic circle. For every realization choose s∈[0,2) so that the coefficient of T_s f at e^(iπt) is real and nonnegative; if the coefficient vanishes, choose s=0. This is a measurable rule applied to a single sample. Denote its aligned field by F and its mean profile by g=E F. Since F is real, both first-pair coefficients of g equal E|f̂(1)|.

For independent samples f_1,f_2, the aligned fields are still independent. Their inner product is an overlap at one permissible relative shift. Thus

    E sup_t |⟨f_1,T_t f_2⟩|
       ≥ E ⟨F_1,F_2⟩
       = ||g||_2²
       ≥ 2 (E |f̂(1)|)^2.

This avoids any lower bound on the other harmonic contributions for individual pairs: their contributions in the *expected aligned overlap* are squares of mean aligned coefficients, hence nonnegative. The same single-sample rule also aligns an entire bank at once to obtain this lower bound for each expected realized edge overlap; it need not realize every pair's optimum.

For a real antiperiodic sign field, phase rotation gives |f̂(1)|≤∫_0^1|cos(πt)|dt=2/π, so E|f̂(1)|≥(π/2)E|f̂(1)|². Lagrange's exact sign spectrum gives q_1=E|f̂(1)|²=(2/π) J_0(π/2). Combining with D=(1−sup |overlap|)/2 gives the claimed bound. The numerical value can be checked by the alternating series J_0(π/2)=Σ_(j≥0)(−1)^j (π²/16)^j/(j!)² whose terms decrease. No Gaussian assumption on the sign Fourier coefficients is used.

## Variational form for other landmarks

For any bounded random real antiperiodic f, allow any measurable single-field alignment a(f)=T_(s(f))f and set g_a=E a(f). Then

    sup_a ||g_a||_2 = sup_(||h||_2=1) E sup_t ⟨h,T_t f⟩.

The forward inequality follows by dualizing the L² norm and then maximizing over translations. Conversely for a fixed h one may select a near-maximizing translation measurably by taking the first rational phase within a prescribed error of the supremum; translations are continuous in L². Let the error tend to zero and optimize over h. Squaring the right side gives a lower bound for the expected optimal overlap of two independently sampled fields. The first cosine uses h=√2 cos(πt) and is just an explicit test of this variational bound. This separates a one-field landmark optimization from an unjustified claim that the best pairwise shifts are mutually consistent.
