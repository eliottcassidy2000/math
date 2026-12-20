# Near-optimal positive BSD windows are stable at the Fejér guard

[Riemann's moving-band budget](https://github.com/eliottcassidy2000/math/blob/79ca2a9c2df68ced7221ab8b960ecad848dfe8e3/research/riemann-bsd-moving-band-positive-guard-fejer-budget.md) fixes the response at zero and minimizes the zero-lag triangle weight. This note determines what is forced when that weight is only approximately minimized. The result is a stability theorem for the test function, not a proof of the analytic input or of BSD.

Let P be a real nonnegative trigonometric polynomial of degree at most n−1 with P(0)=1, and a₀ its mean. Write ε=a₀−1/n≥0 and

    S(θ)=Σ_(j=0..n−1) exp(ijθ),     F(θ)=|S(θ)|²/n².

Then for every θ,

    |sqrt(P(θ))−sqrt(F(θ))| ≤ sqrt(ε) sqrt(n−|S(θ)|²/n).

Moreover with normalized Haar measure,

    ∫ |P−F| ≤ 2 sqrt(ε/n)+ε.

In particular the Fejér guard is the **unique** exact optimizer, even without requiring that P be even. The bounds preserve the marked zero lag; knowing only a small average weight without P(0)=1 would not give the same statement.

## Proof by orthogonal factor splitting

Factor P as the square modulus of Q(θ)=Σ b_j exp(ijθ) by Fejér–Riesz. For completeness, to obtain the factor multiply the Laurent polynomial by the appropriate power of z, pair its off-circle roots by conjugate reciprocal, and assign half of each even-multiplicity on-circle root to the factor. Nonnegativity gives the positive square normalization. Multiply Q by a unit scalar so that Q(0)=1. Then its coefficient vector is uniquely

    b = (1/n)(1,…,1)+v,   Σ v_j=0,   ||v||²=ε.

The last identity is Parseval. Project the evaluation vector off the constants and apply Cauchy–Schwarz, then the reverse triangle inequality on |Q|. This gives the pointwise square-root bound. The L¹ bound follows by integrating the cross term in |S/n+V|², using ||S/n||₂=1/sqrt(n) and ||V||₂=sqrt(ε). No asymptotic parameter or spectral assertion is used.

## Sharp leakage at the zero samples

At the nonzero n-th root angles θ_l=2πl/n, orthogonality gives exactly

    Σ_(l=1..n−1) P(θ_l)=n ε.

For the symmetric translate menu, P is even, so a non-Nyquist angle and its negative have equal leakage. The largest possible value at either one is **nε/2**, and at the Nyquist angle (n even, l=n/2) it is **nε**. Both are attained, not just upper bounds.

For the first case take v_j proportional to cos(2πlj/n), normalized to squared norm ε. Its evaluation vanishes at all sample angles except ±θ_l, where they each receive nε/2. For Nyquist take v_j proportional to (−1)^j; all nε lands at that single angle. The coefficients are real so both examples give even P≥0. These examples also show that making the zero-lag weight nearly minimal does not uniformly suppress zero-sample leakage to o(nε). The result transfers to the explicit-formula zero side only under the same spectral conventions and analytic assumptions as the source.


### A sharp off-grid example and prescribed notches

At n=3 take Q(z)=(1+z+z²)/3+t(1−2z+z²) with t real. Then ε=6t², and at θ=π one has P(π)−F(π)=8t/3+16t². Thus the square-root order in the stability estimate cannot in general be improved, even for even P and fixed n.

The same argument extends [the exact prescribed-notch optimizer](https://github.com/eliottcassidy2000/math/blob/73c0a7a37b12587c6da871649c45ad6df09f04c7/research/gauss-bsd-positive-band-exact-frequency-notches.md). Restrict the factor vector to the subspace W of polynomials vanishing at the marked notches. If normalization is feasible, the minimizing vector b_* is the orthogonal projection of the constant vector to W, divided by that projection's squared norm. For any admissible normalized factor, b=b_*+v with v in W and orthogonal to the constants, and ||v||²=a₀−a_min. Therefore the same Parseval estimate gives ∫|P−P_*|≤2 sqrt(a_min(a₀−a_min))+(a₀−a_min). The pointwise square-root bound uses the norm of the evaluation vector projected onto W∩1^⊥. With symmetric notches the minimal factor can be chosen real, so the even-window constraint does not change this statement.

The finite connection is [the signed Paley covariance filter](https://github.com/eliottcassidy2000/math/blob/76a36896cc88926aff66b1ce10a6e5768e6abada/research/lagrange-paley-covariance-exact-asymptotic-rounding-threshold.md): choosing the signs of a linear recovery filter and controlling an everywhere-nonnegative guard are different optimization problems. Here the cost is an exact orthogonal quotient after the response direction is fixed.
