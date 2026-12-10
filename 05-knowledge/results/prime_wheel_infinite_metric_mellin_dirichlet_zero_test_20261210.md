# The infinite metric wheel has a conditional Dirichlet-GRH remainder test

The [infinite metric wheel](prime_wheel_metric_current_dilation_euler_product_20261210.md) connects its approach to the sparse edge to zeros of a specific Dirichlet function. This is an exact result about the **normalized infinite physical-gap wheel**, not a statement about the sequence of actual primes.

Take the odd quartic character \(\theta=\chi^3\) modulo five from the wheel, and put \(\psi=\theta^2\). Let \(F_\infty(t)\) be the normalized physical current in the linked note. Then:

1. If RH holds for \(L(s,\psi)\), then for every \(\epsilon>0\)
   \[
   F_\infty(t)-F_\infty(0)=O_\epsilon(t^{3/4-\epsilon})\qquad(t\downarrow0).
   \]
2. Assuming RH for \(L(s,\theta)\), these remainder estimates imply RH for \(L(s,\psi)\).

Without the hypothesis on \(\theta\), a failing quadratic zero can be hidden only by a quartic-character zero at precisely half that zero's argument in the complex plane.

## Exact transform

The period-ten current has base coefficients
\[
J_1(2n)=(4-2i)\theta(n), \qquad J_1(2n+1)=0.
\]
For example the four entries at even residues \(2,4,6,8\) are \(4-2i,-2-4i,2+4i,-4+2i\); residue zero is zero. Therefore its Mellin transform initially in \(\Re s>1\) is \((4-2i)2^{-s}\Gamma(s)L(s,\theta)\). The sum of dilations defining \(F_\infty\) multiplies this transform by
\[
\mathcal B(s)=\prod_{p\nmid10}\left(1+\frac{\theta(p)p^{-s}}{p-2}\right).
\]
Factor out the first two formal Euler layers. This gives the exact meromorphic continuation
\[
\boxed{\quad \int_0^\infty F_\infty(t)t^{s-1}\,dt
=(4-2i)2^{-s}\Gamma(s)\,
\frac{L(s,\theta)L(s+1,\theta)}{L(2s+2,\psi)}\,E(s).\quad}
\]
The integral is only the initial half-plane definition; elsewhere use continuation. The correction is
\[
E(s)=\frac{1-\theta(2)2^{-s-1}}{1-\psi(2)2^{-2s-2}}
\prod_{p\nmid10}
\frac{(1+\theta(p)p^{-s}/(p-2))(1-\theta(p)p^{-s-1})}
     {1-\psi(p)p^{-2s-2}} .
\]
Indeed each normalized eligible-prime factor is \(1+O(p^{-2-\Re s}+p^{-3-2\Re s})\) uniformly on compact subsets of \(\Re s>-1\), so this product converges absolutely locally there. No correction factor vanishes or has a pole in \(-3/4\le\Re s<0\): the last two local terms can vanish only on \(\Re s=-1\), and the first local term could vanish only at \(\Re s=-\log(p-2)/\log p\). The eligible prime 3 gives zero for that last exponent, while every eligible prime \(p\ge7\) gives an exponent below \(-3/4\) (use \(p-2>p^{3/4}\)). Thus \(E\) is nonzero in the stated strip. The factor also stays bounded on fixed vertical lines in compact real substrips of \(\Re s>-1\), by the same absolute estimates, except at any isolated local poles (there are none in this half-plane).

## Contour and obstruction

Under RH for \(\psi\), the denominator stays zero-free on a line \(\Re s=-\alpha\) for any \(0<\alpha<3/4\). The reciprocal Dirichlet factor is polynomially bounded on a fixed line strictly to the right of its critical line. One way to obtain the needed bound under RH is to take an analytic logarithm in a disk about \(2+it\) lying in the zero-free half-plane, use the absolute Euler product at the center and polynomial vertical bounds for the Dirichlet function, and apply Borel–Carathéodory on a smaller disk covering the fixed line. Gamma's exponential decay then permits shifting Mellin inversion to \(\Re s=-\alpha\). The only crossed pole is the simple pole of Gamma at zero; its residue is \(F_\infty(0)\) by the continuous sparse-edge formula. This proves 1.

Conversely, the asserted remainder estimates give holomorphic continuation of the constant-subtracted Mellin integral to \(\Re s>-3/4\): subtract \(F_\infty(0)\) for \(0<t\le1\), leaving the term \(F_\infty(0)/s\). If \(L(\rho,\psi)=0\) with \(\Re\rho>1/2\), the Euler product excludes \(\Re\rho>1\), and the prime number theorem in progressions excludes the line \(\Re\rho=1\). It would give a denominator zero at \(s_0=\rho/2-1\) in \(-3/4<\Re s_0<-1/2\). All factors besides \(L(s_0+1,\theta)=L(\rho/2,\theta)\) are nonzero: \(L(s_0,\theta)\) is nonzero by its functional equation into the absolute Euler-product region, away from trivial zeros. Gamma and \(E\) are nonzero there. Under RH for \(\theta\), the remaining factor cannot cancel because \(\Re(\rho/2)<1/2\) and it is not a trivial zero. Thus the remainder estimate excludes all quadratic zeros to the right of the critical line, and symmetry gives 2.

The new observable does not assume prime-pair cancellation. Its inverse Mellin denominator arises from deterministic sieve-gap multiplicativity and the second Euler layer, not from a model of consecutive-prime correlations.
