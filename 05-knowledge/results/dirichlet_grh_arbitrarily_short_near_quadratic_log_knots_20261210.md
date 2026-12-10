# Short-band Dirichlet GRH on near-quadratically many logarithmic knots

December 10, 2026. Combines the seminar's arbitrarily short [quadratic band principle](https://app.slack.com/archives/C0CR5PHT4LR/p1796870970982049) with high-order interpolation, without requiring checks at every integer or using any zero locations. The new ingredient is an infinitely smoothed positive kernel whose Mellin transform still cannot hide an off-line zero.

Fix any rational \(A>1\) and modulus \(q\). There is a fixed computable nonnegative kernel \(K\), supported in \([1/A,1]\), so that Dirichlet GRH for the primitive characters inducing characters modulo \(q\), **including \(\zeta\)**, is equivalent to the quadratic short-band test below at only \(O((\log X)^2(\log\log X)^3)\) integer cutoffs through \(X\). They are prescribed independently of primes or zeros.

Put \(u_n^2(\log(u_n+e))^3=n\); take integer \(X_n\) by rounding a rational approximation to \(e^{u_n}\) within \(1/4\). Write
\[
F_\chi(X)=\sum_{X<p<AX}\chi(p)p^{-2}K(X/p),\quad
V(X)=\sum_{X<p<AX}p^{-2}K(X/p),\quad
B(X)=\int_X^{AX}\frac{z^{-2}K(X/z)}{\log z}\,dz .
\]
For all sufficiently large \(n\), test
\[
 X_n\left(\sum_{\chi\bmod q,\ \chi\ne\chi_0}|F_\chi(X_n)|^2+
          |V(X_n)-B(X_n)|^2\right)\le C_{A,q}^2 V(X_n)^2 .
\]
One may take a sufficiently large computable \(C_{A,q}\) with fixed slack. The character sum is a residue-class quadratic form by finite Parseval, so the whole comparison uses rational numbers after replacing the weights and the integral by rational enclosures of error \(O(X_n^{-3})\) per weight and \(O(X_n^{-3})\) for the integral. This is a sparsified equivalence, not an unconditional bound. Only the principal channel is needed to specialize to RH.

## Smoothing with no off-line roots

Take positive rational \(\lambda\) with \(2\lambda<\log A\) and set
\[
\ell_j=\frac{\lambda}{j(1+\lfloor\log_2 j\rfloor)^2},\qquad j\ge1 .
\]
The sum \(L\) of these widths is at most \(\lambda\sum_{k\ge0}(1+k)^{-2}<2\lambda\), by grouping \(2^k\le j<2^{k+1}\). Let \(\kappa\) be the density of the sum of independent uniforms on \([0,\ell_j]\). The sum converges and has support in \([0,L]\). The density is smooth: give one distributional derivative to each of the first \(m\) uniforms (total variation \(2/\ell_j\) for its derivative), and use the next two boxes to supply a continuous density. The remaining convolution is by a probability measure. In particular
\[
\|\kappa^{(m)}\|_\infty\le
\frac{2^m}{\ell_1\cdots\ell_m\ell_{m+1}}
\le C^{m+1}m!\,(\log(m+2))^{2m}.
\]
The extra \((m+1)\log^2(m+2)\) from \(\ell_{m+1}^{-1}\) is absorbed into the exponential constant. Define \(K(t)=t^{-3/2}\kappa(-\log t)\). At \(s=3/2+z\), its Mellin transform is
\[
M(3/2+z)=e^{-Lz/2}
       \prod_{j\ge1}\frac{\sinh(z\ell_j/2)}{z\ell_j/2}.
\]
The product converges normally on compact sets and has no zeros off the imaginary \(z\)-axis: the factors differ from one by an absolutely summable sequence on compact sets, and every factor's zeros are purely imaginary. Thus \(M\) cannot erase a zero inside \(1<\Re s<3/2\), but it has rapid decay on vertical strips by smooth compact support. It is positive at 1 and \(3/2\).

For effective evaluation convolve finitely many rational-width boxes: in log coordinate their density is an explicitly computable piecewise polynomial with rational data. The remaining boxes move the argument by at most their summed width, so the uniform error is at most the Lipschitz bound from the first two boxes times that tail width. This gives arbitrarily precise rational enclosures for \(K\) and for its finite integral. This is a computability statement, not an efficiency assertion.

## From sampled critical bounds to a real-variable envelope

On GRH the usual smoothed explicit formula gives \(F_\chi(X)=O_{A,q}(X^{-3/2}/\log X)\) at all real \(X\) for nonprincipal characters; the same holds for \(V(X)-B(X)\) on RH. For clarity, use the Mangoldt explicit formula with exponent \(2+v\) on \(0\le v\le1\), shift right to \(7/4+v\), subtract the prime-square term of size \(O(X^{-3/2-v})\), and integrate in \(v\) to remove \(\log p\) as in the [positive beta gate](beta_grh_rational_prime_gate_under_nine_20261210.md). In the principal case the pole term integrated over \(v\ge0\) is exactly \(B\); all remaining terms have the asserted bound. Rapid decay of \(M\) and the effective fixed-conductor zero count supply an absolute, computable estimate for the zero sum under GRH. Also \(V(X)\sim M(1)/(X\log X)\) unconditionally by the prime number theorem. Take \(C_{A,q}\) larger than the resulting ratio bound, with slack for rational approximation.

Conversely let \(f(u)\) be \(e^u\) times any of the complex residuals \(F_\chi(e^u)\) or \(V(e^u)-B(e^u)\). Its derivatives satisfy the same shape of bound as \(\kappa\), with perhaps a larger constant:
\[
 |f^{(m)}(u)|\le C^{m+1}m!\,(\log(m+2))^{2m},\qquad u\ge2 .
\]
For a prime summand the \(u\)-dependent expression is \(e^{-u/2}p^{-1/2}\kappa(\log p-u)\); on its support the prefactor is \(O(e^{-u})\) and there are \(O(e^u)\) terms even with trivial counting. Leibniz's rule gives the estimate. The integral channel satisfies the identical bound by integrating this expression with \(dp/\log p\). All endpoint derivatives vanish as required since the kernel is smooth with compact support.

The sampled inequality gives \(|f(\log X_n)|=O(e^{-(\log X_n)/2})\). Nearby log knots have spacing \(\asymp h=(u(\log u)^3)^{-1}\), uniformly over \(O(u)\) consecutive knots; rounding \(X_n\) changes their logs by \(O(e^{-u})\). Interpolate at \(m=\lfloor\delta u\rfloor\) consecutive nearby knots, starting with the last one below \(u\). For each \(j\) the node separations in its denominator are bounded below by \((c h)^{m-1}j!(m-1-j)!\); all numerator distances are at most \(C m h\). The sum of the absolute Lagrange coefficients is therefore at most \(D^m\) for a fixed \(D\). The remainder for real and imaginary parts, bounded by the derivative estimate times the product of node distances divided by \(m!\), is
\[
 O\big((C m h(\log(m+2))^2)^m\big)
 \le O\big((C\delta/\log u)^{\lfloor\delta u\rfloor}\big).
\]
It beats any fixed exponential in \(u\). The node values contribute at most \(O(D^m e^{-u/2})\) since all nodes are at distance \(O(mh)=o(1)\). For any \(\epsilon>0\) choose the fixed \(\delta>0\) small enough to absorb \(D^m\) into \(e^{\epsilon u}\). Then the full **real** residuals are \(O_\epsilon(X^{-3/2+\epsilon})\). This interpolation is accepted with epsilon loss because the target is exclusion of zeros strictly off the line, not a uniform critical-line estimate.

In particular the Mellin integrals of the residuals are holomorphic in \(1<\Re s<3/2\). There they continue the prime series from its initial domain, multiplied by \(M(s)\), up to entire terms from the lower cutoff. For nonprincipal characters this is \(\log L(2-s,\chi)\) with a holomorphic correction from higher prime powers; for the principal residual additionally subtract the integral channel, which removes precisely the logarithmic pole of \(\log\zeta(2-s)\) at \(s=1\) and has no singularity at any off-line zero. Since \(M\) has no zeros in the open detection strip, any zero with real part \(>1/2\) would give a nonremovable logarithmic singularity there. The functional equations (pairing conjugate characters as necessary) finish the equivalence.
