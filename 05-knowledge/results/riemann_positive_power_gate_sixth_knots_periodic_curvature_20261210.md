# Periodic curvature reduces the positive square-gate RH test to sixth powers

[Shannon's positive square-gate area](riemann_one_sided_integer_area_positive_square_gate_weights_20261210.md) gives a one-sided RH test at square knots by bounding its curvature uniformly. [Kaczynski's ternary comparator](riemann_square_gate_ternary_dilation_rational_comparator_20261210.md) cancels both main terms exactly. Retaining the **periodic** parts of the curvature gives a stronger interpolation bound: the same comparator needs only **sixth-power knots**, still using positive endpoint weights and without evaluating any periodic correction in the test. More generally a power-\(\ell\) gate needs only \(2(\ell+1)\)-st powers.

## Statement

For an integer \(\ell\ge2\), put
\[
 a_\ell(n)=\prod_{\substack{p>2\\p^\ell\mid n}}(1-p^{-\ell}),\qquad
 A_\ell(X)=\frac12\sum_{n\le X}(X-n)^2a_\ell(n),\qquad
 T_\ell(X)=A_\ell(9X)-36A_\ell(3X)+243A_\ell(X).
\]
Fix either sign throughout. Then RH is equivalent to the one-sided bound
\[
 \pm T_\ell\bigl(m^{2(\ell+1)}\bigr)
   \le C_\epsilon \bigl(m^{2(\ell+1)}\bigr)^{1+1/(2\ell)+\epsilon}
\]
for every \(\epsilon>0\) and all sufficiently large integers \(m\). In particular \(\ell=2\) uses \(X=m^6\) and target \(O_\epsilon(m^{15/2+\epsilon})\). All three area sums are positive rational inputs; the combined kernel can be separated into two positive rational sums, with the same \(9X/5\) breakpoint as in Kaczynski's square-knot result. There are no \(\pi\) terms.

## Periodic primitive and the \(h^{1+1/\ell}\) interpolation law

Set
\[
 C_\ell=\sum_{d\ {\rm odd}}\mu(d)d^{-2\ell},\qquad
 B_\ell=\tfrac12\sum_{d\ {\rm odd}}\mu(d)d^{-\ell},\qquad
 R_\ell(X)=A_\ell(X)-C_\ell X^3/6+B_\ell X^2/2 .
\]
The exact cumulative floor identity yields, almost everywhere,
\[
 R_\ell''(x)=\sum_{d\ {\rm odd}}\frac{\mu(d)}{d^\ell}\psi(x/d^\ell),
 \qquad \psi(u)=\tfrac12-\{u\}.
\]
The periodic function \(G(u)=-B_3(\{u\})/6\), where \(B_3(z)=z^3-\tfrac32z^2+\tfrac12z\), is a bounded twice-primitive of \(\psi\). Its first derivative is continuous at the integers. For a cutoff \(D\ge1\), subtract
\[
 G_D(x)=\sum_{\substack{d\le D\\d\ {\rm odd}}}\mu(d)d^\ell G(x/d^\ell).
\]
It satisfies \(\|G_D\|_\infty\ll_\ell D^{\ell+1}\); the remaining curvature obeys \(\|(R_\ell-G_D)''\|_\infty\ll_\ell D^{1-\ell}\). Thus the difference between \(R_\ell\) and its linear interpolant on **any** interval of length \(h\ge1\) is
\[
 O_\ell(D^{\ell+1}+h^2D^{1-\ell})
   =O_\ell(h^{1+1/\ell}),\qquad D\asymp h^{1/\ell}.
\]
Equivalently, each divisor contributes at most a constant times \(\min(d^\ell,h^2/d^\ell)\) to the defect. The periodic primitive is an analysis device; the actual test uses the original function values at the two knots only. The same bound holds for \(T_\ell\) because the cubic and quadratic parts cancel and the three fixed real dilations just rescale \(h\). At the stated power knots, \(h=O(X^{1-1/(2(\ell+1))})\), so \(h^{1+1/\ell}=O(X^{1+1/(2\ell)})\). The interpolant uses nonnegative coefficients, and therefore transfers either one-sided bound to all real \(X\), with no assumption on the other side.

## Why this still tests RH

The unrestricted one-sided criterion for \(R_\ell\) follows as in the square-gate proof; here are the order changes. On RH the odd Möbius sums satisfy \(M_{\rm odd}(y)=O_\epsilon(y^{1/2+\epsilon})\) by the [Mertens estimate](https://sites.math.rutgers.edu/~zeilberg/EM18/TitchmarshZeta.pdf#page=190) and the dyadic removal of even \(d\). For an odd divisor \(d\), its integrated curvature weight before multiplication by \(\mu(d)\) is
\[
 I_X(d)=d^{-\ell}\int_0^X(X-u)\psi(u/d^\ell)\,du.
\]
Below \(d=X^{1/\ell}\), the periodic primitive gives \(I_X(d)=cX+d^\ell(G(X/d^\ell)-G(0))\) for a constant \(c\), so \(|I_X|\ll X\), \(|I_X'|\ll X/d\). Above that cutoff, direct integration on \(0\le u/d^\ell\le1\) gives \(|I_X|\ll X^2d^{-\ell}\), \(|I_X'|\ll X^2d^{-\ell-1}\). Partial summation on the two ranges gives \(R_\ell(X)=O_{\ell,\epsilon}(X^{1+1/(2\ell)+\epsilon})\).

For the converse the positive Laplace transform of this residual gives \(H_\ell(t)-C_\ell/t+B_\ell\), where \(H_\ell(t)=\sum_{n\ge1}a_\ell(n)e^{-nt}\), after multiplying the integral by \(t^3\). The Mellin factor of \(H_\ell\) is
\[
 \frac{\Gamma(s)\zeta(s)}
 {\zeta(\ell(s+1))(1-2^{-\ell(s+1)})}.
\]
An off-line zero \(\rho\) with \(\Re\rho>1/2\) gives an uncanceled nonreal pole at \(s=\rho/\ell-1\); the numerator has no zeros in the negative strip \(-1<\Re s<0\). The real poles at 1 and 0 are removed by centering, and there is no real pole in \((-1,0)\). The [one-sided nonnegative Mellin argument](riemann_one_sided_integer_area_positive_square_gate_weights_20261210.md) therefore excludes every such off-line pole from the postulated envelope. This proves RH.

Finally, writing \(E f(X)=f(3X)\), we have \(T_\ell=(E-9)(E-27)R_\ell\). Unconditionally \(R_\ell'(X)=O_\ell(X^{1/\ell})\): after one integration, each divisor contributes \(O(\min(1,X/d^\ell))\) because \(\psi\) has a bounded periodic first primitive. Hence \(R_\ell(X)=O_\ell(X^{1+1/\ell})\), with exponent below two. The inverse of each factor \(3^p-E\) on that growth class is the convergent **positive** series \(\sum_{j\ge0}3^{-p(j+1)}E^j\), for \(p=2,3\). Once interpolation extends the one-sided bound on \(T_\ell\) to all real inputs, these positive inverses transfer exactly the same side to \(R_\ell\). The other direction follows immediately from the two-sided bound on RH. This proves the sparse rational comparator without needing the dilations themselves to preserve the power mesh.
