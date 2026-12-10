# The arithmetic energy tells whether the rightmost zero abscissa is attained

December 10, 2026. This extends the seminar's energy-exponent and lag-readout results **without assuming GRH**. Above the critical line, the same prime-band statistic distinguishes a rightmost line containing actual zeros from a mere supremum approached at larger heights. No gap to the next real part and no linear independence of ordinates are needed.

Use any finite family of primitive Dirichlet channels, optionally with the principal subtraction for \(\zeta\). Let \(F_\chi(X)\) be the log-free prime gate from the [integer prime tent](dirichlet_grh_octave_energy_integer_prime_tent_20261210.md) in its \(p^{-2}K(X/p)\) normalization. Its Mellin transform \(M(s)\) is nonzero for \(1\le\Re s\le3/2\), and decays quadratically on bounded vertical strips. Write \(\beta\) for the supremum of real parts of the nontrivial zeros of the retained functions. Suppose \(\beta>1/2\) (it may equal one), and set
\[
G_\chi(u)=u\,e^{(2-\beta)u} F_\chi(e^u),\qquad
P_\chi(u)=-\sum_{\Re\rho=\beta}M(2-\rho)e^{i(\Im\rho)u}.
\]
Include all multiplicities, and regard the sum as zero when there are no zeros on that line. Then, uniformly as \(u\to+\infty\),
\[
G_\chi(u)=P_\chi(u)+o(1).
\]
This is an absolute-frequency expansion, including when zeros strictly left of the rightmost line approach it arbitrarily closely.

In particular, for \(E(T)=\int_2^T x^2\sum_\chi |F_\chi(x)|^2dx\), let \(a=2\beta-1>0\). There is an exact right-edge profile
\[
\frac{(\log T)^2 E(T)}{T^{2\beta-1}}
= \int_0^\infty e^{-a v}\sum_\chi |P_\chi(\log T-v)|^2dv +o(1).
\]
Thus:
- If some retained zero attains \(\beta\), then \(E(T)\asymp T^{2\beta-1}/(\log T)^2\) for **all** sufficiently large \(T\), with a strictly positive lower constant.
- If no zero attains \(\beta\), then \(E(T)=o(T^{2\beta-1}/(\log T)^2)\). By the [energy-exponent identity](dirichlet_grh_cumulative_energy_zero_abscissa_and_tail_constant_20261210.md) its logarithmic growth exponent is still \(2\beta-1\).

The leading logarithmic scale thus holds information that the growth exponent alone cannot see.

## Right-edge lag readout

Write \(a_\chi(\gamma)=-m_\chi(\beta+i\gamma)M(2-\beta-i\gamma)\) for the coefficient at \(\gamma\). Then
\[
\lim_{U\to\infty}\frac1U\int_U^{2U}G_\chi(u)\overline{G_\psi(u+h)}\,du
=\sum_\gamma a_\chi(\gamma)\overline{a_\psi(\gamma)}e^{-i\gamma h},
\]
uniformly for all \(h\ge0\). Fourier–Bohr extraction in the lag recovers the ordinates and multiplicities **on that rightmost line**, and comparisons across channels recover shared ordinates. This is not restricted to zeros on \(1/2\). If the supremum is unattained, every such limiting kernel vanishes even while the exponent still detects failure above the critical line.

## Proof

First use the Mangoldt version with denominator exponent \(2+v\), \(0\le v\le1\). Shift the contour past **all** nontrivial zeros to the line \(\Re(2+v-s)=-1/4\). This line has no zeros regardless of GRH: the functional equation reflects it to \(5/4\), with no gamma singularities there or at \(-1/4\). The functional equation and absolute Euler series on the reflected line bound \(L'/L\) by \(O(\log(2+|\Im s|))\). Choose horizontal heights avoiding the zeros by an inverse logarithmic distance, using the ordinary zero count, so the horizontal limits vanish by quadratic Mellin decay. A trivial zero at 0, when present, costs \(O(X^{-2-v})\); remove the principal pole if appropriate. Hence the part on the new line and the trivial corrections are smaller than \(O(X^{-3/2-v})\). The same estimate, with fixed logarithmic factors, bounds removal of prime powers of degree at least two by trivial prime-power counting. Since \(\beta>1/2\) these terms vanish after multiplication by \(X^{2-\beta}\log X\) and log removal. The principal pole integrated in \(v\ge0\) is exactly the smooth unsigned main term, as in the short-band criteria.

The zero terms in the Mangoldt series are \(-X^{\rho-2-v}M(2+v-\rho)\). Integrating in \(v\ge0\) removes \(\log p\), and the part \(v>1\) is negligible by the fixed-band absolute bound. The factors \(M(2+v-\rho)\) are dominated uniformly by \(C(1+|\Im\rho|)^{-2}\); the latter is summable over zeros with multiplicity. For each fixed zero, \((\log X)\int_0^1 X^{-v} M(2+v-\rho)\,dv\to M(2-\rho)\). Uniform summability passes this inside the sum because \(|X^{\rho-\beta}|\le1\). The factors for \(\Re\rho<\beta\) then disappear by another application of dominated convergence, even if their exponential convergence is individually arbitrarily slow. This proves the claimed expansion.

For the energy, use \(u=\log T\) and \(v=u-\log x\). The normalized energy is the integral of \(e^{-av}(u/(u-v))^2 \sum_\chi|G_\chi(u-v)|^2\) up to \(v=u-\log2\). On \(v\le u/2\) dominated convergence permits replacing \(G\) by \(P\) and the rational prefactor by 1; on \(v\ge u/2\) exponential decay makes the error \(o(1)\). For the lower bound when the line is attained, the \(\ell^1\) coefficient series gives uniformly in translations the ordinary long-interval mean of \(\sum|P_\chi|^2\), equal to the positive number \(\sum_{\chi,\gamma}|a_\chi(\gamma)|^2\). Indeed truncate the series, average unequal frequency pairs, and bound the uniform tail. Hence some fixed interval length \(V\) has average at least half that number on *every* translate; restricting the exponential convolution to \(0\le v\le V\) gives the desired uniform positive lower bound. The same finite-frequency truncation proves the lag identity, with its error independent of \(h\) since lag phases have unit modulus and both arguments of the \(o(1)\) remainder are at least \(U\).
