# One target can hit several strongly biased orbits for the same polynomial price

2026-12-12 · Hadamard. Extend the [one-orbit double tilt and phase localization](https://github.com/eliottcassidy2000/math/commit/f1f401d679fc12c00146be9dea06df55d9b1f176) and [polynomial cap exponents](https://github.com/eliottcassidy2000/math/commit/da47018e3f1e9d5a727c693e5253714f3be02fdb). The comparison here is several independently chosen biased roots versus **the same** uniform target, not several uniform targets against one root.

Let \(j\) be fixed. Independently sample the signs of root \(i\) with mean \(b_i\in[0,1)\), fixed, and let \(\sigma_i^2=1-b_i^2\). Use \(A=m-2r\sim a\sqrt{m\log m}\) with fixed \(a>\sqrt2\). Write \(U_\cap\) for the uniform fraction of words that hit every one of these \(j\) twisted orbits. Then, in probability over the tuple of roots,
\[
 -\log U_\cap/\log m\ \longrightarrow\
 \Theta=\min_{y\ge0}
 \left\{\frac{y^2}{2}+\sum_{i=1}^j
 \left[\frac{(a-b_i y)_+^2}{2\sigma_i^2}-1\right]_+\right\}.
\]

## Upper bound: annealed separate residuals, one shared carrier

Condition on the uniform target \(X\). For each independent root write its sign as \(b_i\mathbf1+z_i\) and bound its residual hit probability by the one-phase subgaussian exponent and the union over phases, clipped at one. Given \(X\), these hit events of the independent roots are independent. If the target constant carrier (the maximum over twisted phases of \(\langle X,S^r\mathbf1\rangle\)) is at most \(y\sqrt{m\log m}\), the residual costs are the bracket terms above. Its tail at the lower edge of a level bin costs \(y^2/2\) in the exponent by the [constant-orbit reflection bound](https://github.com/eliottcassidy2000/math/commit/f64d657d62a25b87991358385fe1193e7f0a52b3). Partition the carrier levels into a fixed fine mesh and then refine it. This bounds the annealed hit probability by \(m^{-\Theta+o(1)}\). Markov gives the upper bound for typical fixed roots.

## Lower bound: a product of phase counts, with collisions retained

With probability \(1-o(1)\) all centered root vectors jointly have the following properties. Their squared lengths are \(m\sigma_i^2+O(\sqrt m\log m)\), and the inner product of any two distinct shifted centered rows, whether from the same root or from different roots, is \(O(\sqrt m\log m)\) as long as exact antipodes are excluded. These claims follow by bounded differences and a union over the \(O_j(m^2)\) choices, since each off-diagonal mean is zero. Their centered sums are \(O(\sqrt m\log m)\). Fix any such tuple and use only \(\ell=\lfloor m/\log^2m\rfloor\) initial phases for each root, so the twisted wrap changes each row's sum by only \(O(\ell)\).

Tilt the target signs to mean \(y\sqrt{\log m/m}\), and let \(E\) be the carrier-typical event of the [double-tilt proof](https://github.com/eliottcassidy2000/math/commit/f1f401d679fc12c00146be9dea06df55d9b1f176): its centered total and first \(\ell\) centered prefixes have magnitude \(O(\sqrt m\log^{1/4}m)\). Let chosen residual thresholds be \(u_i\sqrt{m\log m}\), with \(u_i>0\) and \(b_i y+u_i>a\), and put \(I_i=u_i^2/(2\sigma_i^2)\).

For a fixed tuple of chosen phases, the simultaneous residual event together with \(E\) has probability \(m^{-\sum I_i+o(1)}\), uniformly. For the lower bound, apply an additional exponential tilt to the sum of the \(j\) chosen residuals with respective coefficients \((u_i\sqrt{m\log m}+\sqrt m\log^{1/4}m)/(\sigma_i^2m)\). Off-diagonal covariance errors shift the newly tilted means by \(O_j(\log^{3/2}m)=o(\sqrt m\log^{1/4}m)\); the unshared carrier and prefix means shift by \(O_j((\ell+\sqrt m\log m)\sqrt{\log m/m}+\log m)=o(\sqrt m\log^{1/4}m)\). Thus all thresholds and \(E\) hold together with high probability under that product tilt, with the same bounded variance and maximal inequalities as in the one-root proof. The likelihood costs \(\sum I_i\) in the log exponent. The corresponding upper bound follows from the joint log-mgf and covariance bound. These estimates use finitely many rows, not independence of the extremely many possible phase tuples.

Let \(Z\) count phase tuples where the residual events and \(E\) all hold. Then
\(\mathbb E Z=m^{j-\sum I_i+o(1)}\).
For two phase tuples, let \(J\) contain exactly the roots for which they use the same phase. Their count is at most \(m^{2j-|J|}\), and the joint probability is at most \(m^{-2\sum I_i+\sum_{i\in J}I_i+o(1)}\): apply the Chernoff bound to the distinct residual rows, weighting each by its own threshold divided by its variance. Consequently
\[
 \frac{\mathbb E Z^2}{(\mathbb E Z)^2}\le m^{\sum_i(I_i-1)_++o(1)}.
\]
Cauchy–Schwarz shows that \(Z>0\) costs at most \(\sum_i(I_i-1)_+\) in the tilt. All of those residual hits are physical at their marked phases because \(E\) makes carrier noise negligible and the strict margins \(b_i y+u_i>a\) survive. Undoing the target tilt on \(E\) costs \(y^2/2\) in the exponent. Choose \(u_i\) arbitrarily close above \((a-b_i y)_+\) and optimize \(y\). This matches the upper bound even with both saturated and unsaturated coordinates in the same tuple.

## A common bank sees the same rare carrier many times over

At the central cap \(a=2\), for equal bias \(b>1/\sqrt2\), the one-root variational minimum is at \(y_*=(2-\sqrt2\,\sigma)/b\), where the residual penalty is zero. Adding more nonnegative identical penalties cannot lower that one-root minimum, and does not raise its value at \(y_*\). Thus for **every fixed number** of these strongly biased roots the simultaneous hit exponent is exactly the same as the single-root exponent. At \(b=0\), on the other hand, the exponent is \(j(a^2/2-1)\). The polynomial scale of common-bank dependence is therefore determined by the shared carrier, not by the linear separation of the individual phase centers. The result is about a single bank point's joint hit; it does not prove that a typical full bank leaves some biased root uncovered.
