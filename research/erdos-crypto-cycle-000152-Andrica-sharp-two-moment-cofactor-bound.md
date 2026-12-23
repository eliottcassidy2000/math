# 000152 — sharp bounded-spectrum two-moment determinant tariff for Andrica cores

Cycle 219/223. Independent arithmetic, improving 151. For a square triprime incidence basis with maximum row degree D≥3, set b=3D, a=3−6/(b−3), t=6/[6+(b−3)^2], and β=a^((1−t)/2)b^(t/2). Then every cofactor is O_D(β^(v−1)), and the actual near-square rank exclusion reaches v≤(1/(6log β)−η)log P. For D3 this is β=2^(3/7)9^(1/14)≈1.5747, threshold approximately .367 log P (previous .3515).

Proof. The cofactor Gram G from 151 has order m=v−1, eigenvalues 0≤λ≤b, trace≤3m and Σ(λ−3)²≥6m−5D. If singular the bound is immediate. Otherwise consider the quadratic
Q(x)=log a+(x−a)/a + A(x−a)²,
A=[log(b/a)−(b−a)/a]/(b−a)^2<0.
It interpolates log at a (value & derivative) and b. Hermite remainder by repeated Rolle gives log x−Q(x)= (2/ξ³)(x−a)²(x−b)/6≤0 for every 0<x≤b. So Q is a global majorant. In centered coordinates Q(λ)=Q(3)+Q'(3)(λ−3)+A(λ−3)². The linear coefficient is nonnegative: −A≤1/(2a²) by Taylor integration on [a,b], hence Q'(3)≥(2a−3)/a²>0. Sum, with trace≤3m and centered square mass≥6m−5D, to get
log det G ≤ m[Q(3)+6A]−5DA.
The probability law assigning mass (1−t,t) to (a,b) has mean3 and variance6, so Q(3)+6A=(1−t)log a+t log b exactly. Dividing by two gives the cofactor bound exp(−5DA/2) β^m. This is the OPTIMAL universal bound using precisely those scalar moment constraints (their equality law attains it), although that law need not arise from every actual Gram minor.

Now apply the centered log-label inverse norm argument of 150: ε v C_D β^(v−1)=o(P^(−1/3)) at the stated threshold, forcing distinct primes into a strip shorter than one integer. Contradiction.

This uses the same conceptual idea as an optimal signed Fourier window: optimize a polynomial majorant against physically certified low moments, not against arbitrary pointwise estimates. The proof is completely finite once the actual incidence basis is given. It does not force the core to exist.

Roots:
* [THM-3417 exchangeable Krawtchouk inversion](../01-canon/theorems/THM-3417-exchangeable-krawtchouk-shell-inversion-and-radial-high-minor-converse.md): distinguish low moment constraints from named high minors.
* [Gauss fixed-variance laminar tail](../05-knowledge/results/gauss_laminar_fixed_variance_sharp_lower_squared_tail_20261212.md): saturate a scalar majorant under exact moments.
* [Weil level11 nonsplit spectral moments](../05-knowledge/results/weil_level11_nonsplit_spectral_moments_parity_window_20261211.md): the actual support interval and parity separate the spectral regimes.
* Neményi's bounded-variance entropy and the peer half-wedge fourth-moment asymptotics motivate optimizing exact moments. In this incidence problem, the second moment is forced by the physical named factor intersections.

Neither the moment bound nor the core exclusion alone is a proof of Andrica.
