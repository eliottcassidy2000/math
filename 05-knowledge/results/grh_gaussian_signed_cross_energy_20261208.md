# Gaussian marked energy: exact growth rate, signed cross-energy, and an unconditional ceiling

**PROVED** in the fixed-field Artin/Hecke setting under the usual completed divisor and explicit-formula hypotheses: the energy identity and growth exponent, and the classical zero-free-region ceiling below. **OPEN**: the bounded/subexponential energy of the actual higher-rank arithmetic stream, and the signed cone bound. No GRH proof is claimed.

**Inheritance pass.** The [frequency energy theorem](https://github.com/eliottcassidy2000/math/commit/ea93a8c2c1) proves the positive atomic limit for a single Dirichlet stream *on the line*. The [moving sieve pin](https://github.com/eliottcassidy2000/math/commit/ef253740d9) keeps the shared prime coordinate but explicitly leaves the signed window bound open. The [shrinking dyadic packets](https://github.com/eliottcassidy2000/math/commit/692c988b85) keep the off-critical modes with frequency labels; the [original-window pair model](https://github.com/eliottcassidy2000/math/commit/25fc45c37941820e76078a3f8c9058f14e791a96) rules out throwing away the signed residual. The [two-clock floor](collatz_two_clock_signed_artin_floor_20261208.md) and [relative marker](klein_late_prime_dedekind_marker_20261208.md) motivate checking the cross-energy rather than only the squared norm. The common marks below are prime-side test windows; no unsigned tournament or prime independence is used.

## 1. Exact energy kernel

Use the translated Weil pairing \(K(u)=\sum_\lambda A_\lambda e^{\lambda u}\), \(\lambda=a+i\gamma=\rho-1/2\), centered by removing known pole terms. Take the fixed zero-free tilted compact bump of the two-clock note (the box widths can be changed below), so that the coefficients are absolutely summable and all nonzero signed divisor orders survive. The [explicit formula](https://arxiv.org/abs/math/0101068) gives this stream arithmetically. With \(0<c\le1,\ t>0\), define
\[
 R(t,\eta)=\int_{\mathbb R}g_{\sqrt{ct}}(v)e^{-i\eta v}K(t+v)\,dv,\qquad
 \mathcal E(t)=\sqrt{ct/\pi}\int_\mathbb R |R(t,\eta)|^2\,d\eta,
\]
where \(g_\sigma\) is the probability Gaussian of variance \(\sigma^2\). Plancherel gives an exact second expression
\[
 \mathcal E(t)=\frac1{\sqrt{\pi ct}}\int_\mathbb R e^{-v^2/(ct)}|K(t+v)|^2\,dv .
\]
Thus this full frequency-integrated target retains a real-space signed prime-pair problem; it is not a gain obtained by smoothing away that problem.

Put \(F_c(a)=a+ca^2/2\). Each divisor's packet is
\[
 A_\lambda e^{tF_c(a)}
 e^{it[\gamma+ca(\gamma-\eta)]}e^{-ct(\gamma-\eta)^2/2}.
\]
Completing the square shows that the normalized integrated pair kernel for \(\lambda,\lambda'\), with coefficients removed, is exactly
\[
 e^{t(F_c(a)+F_c(a'))}
 e^{-ct((a-a')^2+(\gamma-\gamma')^2)/4}
 e^{it(\gamma-\gamma')[1+c(a+a')/2]} .
\]
Even two distinct real displacements at the same ordinate separate in the integrated kernel. These formulas follow by absolute coefficient summability and Gaussian domination; no zero separation assumption is used.

## 2. Exact global exponential criterion and an arithmetic-scale ceiling

For a nonempty signed divisor set let \(a_*=\sup_\rho(\Re\rho-1/2)\). Then
\[
 \lim_{t\to\infty} t^{-1}\log \mathcal E(t)=2F_c(a_*).
\]
For the upper bound use the triangle inequality in the normalized frequency \(L^2\); each packet has norm \(|A_\lambda|e^{tF_c(a)}\), and \(F_c\) is increasing throughout the critical strip. For the lower bound pick a divisor with \(F_c(a)\) arbitrarily close to \(F_c(a_*)\). There is a frequency interval near its ordinate where its real packet exponent \(F_c(a)-c(\gamma-\eta)^2/2\) is arbitrarily close to that supremum. On a compact neighborhood only finitely many ordinates/heights can compete above this threshold: the rest are suppressed by the quadratic distance. Except at finitely many crossing frequencies one packet wins strictly; equal ordinates and different displacements have different exponents by monotonicity. A closed subinterval has a uniform exponential gap, and the absolutely summable remainder is dominated there. Integrating over that subinterval gives the claimed lower exponent. This works for signed orders and does not assume the rightmost displacement is attained. In particular a subexponential upper bound, even along an arbitrary sequence \(t\to\infty\), forces line confinement. An empty divisor has identically zero energy.

An actual unconditional upper bound, weaker than the target, follows for a fixed finite Brauer list of Hecke factors. Instead of dyadic-width boxes in the fixed bump, use boxes of half-width \(j^{-2}\), convolve and tilt by \(e^x\). This still gives a smooth compact density and a zero-free transform on the centered strip. On a fixed vertical strip the first \(\lfloor\sqrt{|\gamma|/2}\rfloor\) factors have magnitude at most \(e^{j^{-2}|\Re z|}/2\), and the others at most \(e^{j^{-2}|\Re z|}\); hence \(B(z)\ll e^{-\kappa\sqrt{|\gamma|}}\) there. The [classical fixed-field zero-free region](https://arxiv.org/abs/1510.08086) for the finitely many Hecke factors gives \(a\le1/2-\kappa'/\log(3+|\gamma|)\), reducing \(\kappa'\) to absorb any fixed exceptional real zero. Using the same \(L^2\) triangle bound, split at \(|\gamma|=t^2\): below this cutoff the exponent gains \(\gg t/\log t\); above it the coefficient tail gains \(\gg t\). Thus
\[
 \mathcal E(t)\ll \exp\big((1+c/4)t-\kappa''t/\log(3+t)\big).
\]
The constants are fixed-field, not conductor-uniform. This bound only prices the known zero-free region; it does not reach the critical exponent zero.

## 3. Signed energy shared with a relative marker

Work with the relative Dedekind marker and a nontrivial Artin numerator using common \(b,c\). If the marker's global energy is subexponential, the exponent theorem puts its divisors on the line. The local degree argument in the [marker note](klein_late_prime_dedekind_marker_20261208.md) implies that every nontrivial Artin divisor is supported on its positive divisor: if \(m_{\rm rel}=0\) then the Heilbronn character is constant. Thus no separate GRH assumption for the tested Artin factor is needed.

Write \(R_0\) for the marker packet and \(R_\chi\) for the numerator. For all compactly supported continuous nonnegative tests \(w\),
\[
 \lim_{t\to\infty}\sqrt{ct/\pi}\int w(\eta)\Re(R_\chi(t,\eta)\overline{R_0(t,\eta)})\,d\eta
 =\sum_\gamma w(\gamma)\,b_\chi(\gamma)m_{\rm rel}(\gamma)|B(i\gamma)|^4 .
\]
Line packet overlaps at distinct ordinates have absolute mass suppressed by \(e^{-ct(\gamma-\gamma')^2/4}\); dominated convergence uses both absolutely summable coefficient lists. Each common atom has positive weight apart from the signed order \(b_\chi\). The reference keeps the sign that squaring the numerator destroys. It also uses no exponentially large principal pole contribution. For the two Klein orientations, let \(C_+(w),C_-(w)\) be the corresponding two limits. The exact condition
\(C_+(w)+C_-(w)\ge|C_+(w)-C_-(w)|\) for all such \(w\) (a countable rational tent basis suffices) is equivalent to no poles in either orientation: an isolated negative atom has a single detecting neighborhood.

**Missing arithmetic input.** Bound the reference energy subexponentially in arithmetic coordinates, and bound the localized crossed real energy from below up to \(o(1)\). Both statements concern the actual weighted prime/archimedean data. Calculating Gaussian off-diagonal suppression among *zero modes* is not an estimate for off-diagonal terms among *prime labels*.
