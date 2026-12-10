# The Möbius-corrected metric wheel must oscillate about its sparse limit

Euler's Möbius correction removes the quartic cancellation in the [metric-wheel pole test](prime_wheel_infinite_metric_mellin_dirichlet_zero_test_20261210.md): set
\[
G(t)=\sum_{n\ge1}\frac{\mu(n)\theta(n)}n F_\infty(nt),\qquad
\mathcal MG(s)=\frac{(4-2i)2^{-s}\Gamma(s)L(s,\theta)E(s)}{L(2s+2,\psi)},\quad \psi=\theta^2 .
\]
The Euler factor \(E(s)\) is as in the linked note. The sum is absolutely convergent for \(t>0\). Also \(G(t)=\sum c(d)F_1(dt)\) for the absolutely summable correction coefficients \(c\) in the infinite-wheel note. Since \(\sum |c(d)|d^\alpha<\infty\) for every \(\alpha<1/2\), there is a finite limit \(G(0)\), and \(G(t)-G(0)=O_\alpha(t^\alpha)\) for all such \(\alpha\).

**Unconditionally, at least one of the two real coordinate projections of \(G(t)-G(0)\) changes sign arbitrarily close to zero.** More precisely, for each zero \(\rho=\beta+i\gamma\) of the quadratic \(L(s,\psi)\) with \(\beta\ge1/2\), at least one of the real and imaginary projections sees an uncancelled nonreal pole at \(s_0=\rho/2-1\). Any projection that sees such a pole must oscillate. Under RH for \(\psi\), a simple pole there with residue \(r\) in the projected Mellin transform gives
\[
\limsup_{t\downarrow0}\frac{h(t)}{t^{3/4}}\ \ge |r|,
\qquad
\liminf_{t\downarrow0}\frac{h(t)}{t^{3/4}}\ \le-|r|,
\]
where \(h\) is that real projection. A multiple pole implies unbounded upper and lower normalized oscillations. These are statements about the centered deterministic wheel current, not the prime counting error.

## Why there is no real singularity to support an eventual sign

For real \(\sigma>0\),
\[
L(\sigma,\psi)=\sum_{j\ge0}\big[(5j+1)^{-\sigma}-(5j+2)^{-\sigma}
 -(5j+3)^{-\sigma}+(5j+4)^{-\sigma}\big]>0.
\]
Each block is positive by strict convexity of \(x^{-\sigma}\) (compare two differences of equal length). Consequently the real Mellin line \(s\in(-1,0)\) has no denominator zero. Gamma has no pole there, and \(E\) is holomorphic there; the zero at \(t=0\) of the centered remainder removes the pole at \(s=0\) from the cutoff Mellin transform. Namely write \(H(s)=\int_0^1 h(t)t^{s-1}\,dt\); the \(t\ge1\) tail for the uncentered function is entire and subtracting the constant changes only the real pole at zero, which cancels. Real or imaginary projection of a complex Mellin transform uses the transform at \(s\) and the conjugate at \(\bar s\). Since their two real coordinate transforms recombine to the original one, at least one has any given nonreal pole.

For the nonreal pole claim, \(E\) is nonzero for \(-3/4\le\Re s<0\), and \(L(s,\theta)\) is nonzero in that negative-real-part strip away from its trivial zeros, by the functional equation. Thus every stated quadratic zero produces a pole of \(\mathcal MG\). The [Dirichlet zero-count theorem](https://doi.org/10.1090/mcom/3599) gives nontrivial quadratic zeros, and symmetry puts at least one with \(\beta\ge1/2\).

If \(h\) were eventually of one sign, shorten the integration interval if needed and change its sign to assume it is nonnegative. The abscissa of convergence \(\sigma_c\) of this nonnegative Mellin integral lies between \(\Re s_0\) and \(-1/2\): the pole forces the former lower bound and the unconditional remainder the latter upper bound. A nonnegative Mellin integral has a singularity at its real convergence abscissa. For completeness, after \(t=e^{-u}\) it becomes a Laplace transform of a nonnegative function. If analytic at the abscissa, expand at a real point a little to its right with a disk crossing it. The Taylor coefficients for a move left are nonnegative integrals of the successive \(u^j/j!\). Monotone convergence then gives actual convergence at a real point left of the abscissa, a contradiction. Here \(H(s)\) is analytic at every real point of the indicated interval, hence the eventual sign is impossible.

## Two-sided size under RH

Put \(a=3/4\). By the RH contour estimate, \(H\) is given by its integral for \(\Re s>-a\), and is analytic at \(s=-a\) itself. If \(h(t)\le C t^a\) eventually for some \(C\ge0\), the cutoff Mellin transform of the nonnegative function \(Ct^a-h(t)\) obeys the inequality
\[
|\mathcal M(Ct^a-h)(\sigma+i\gamma')|
\le \mathcal M(Ct^a-h)(\sigma)\quad(\sigma>-a),
\]
where \(\gamma'=\Im s_0\) and the same small cutoff is used on both sides. Multiply by \(\sigma+a\) and let \(\sigma\downarrow-a\). The right limit is \(C\), while the left tends to \(|r|\) at a simple pole and diverges at a multiple pole. Apply the same argument to \(-h\). Thus a mere one-sided signed inequality for the centered wheel at this order cannot be a proof strategy; any positive bias must live in a different term or a different observable.
