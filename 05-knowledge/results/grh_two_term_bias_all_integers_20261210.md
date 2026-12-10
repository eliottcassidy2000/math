# Carrying the two-term GRH spectral optimum into a sign test at every integer

**Proved for an absolute-envelope certificate.** The [uniform two-term spectral optimum](grh_adaptive_signed_uniform_two_term_budget_20261210.md) can be used in the algebraic simultaneous GRH sign test **without discarding small integers** or paying another order-\(L^{-2}\) term in the deterministic bias. Use the effective continuous-pole quadrature specified below rather than the unrefined sum-versus-integral bound, and cut the log-unweighting integral at \(u\asymp\log(1/L)\), not at a fixed 1. This certifies strict negativity at every integer \(N\ge2\) on GRH for the family, with the same converse. It does not identify the least possible sign bias if cancellation between zero terms is exploited.

Use the notation of the [fixed differential test](grh_fixed_arbitrarily_narrow_differential_window_20261210.md), with normalized base mass \(B(3/2)=1\), support \(0\le t\le L\), and \(K(e^{-t})=e^{3t/2}G'(t)\). Write \(G(t)=L^{-1}g(t/L)\) and \(\lambda=\log(1/L)\). The safe, algebraic near-minimizers from the uniform-budget theorem satisfy \(J+J_+=O_{\mathcal F}(1)\). Reproduction and Fourier inversion give
\[
                        \|g\|_1=O(J),\qquad \|K\|_\infty=O(L^{-2}J).
\]
The first bound uses supported \(g\) and \(\|g\|_\infty\ll\|\widehat g\|_1\ll J\); the second uses the absolutely convergent derivative inversion. They do not use a high derivative bound for an increasingly fine grid.

## 1. Give the unweighting tail more room without inflating the spectral term

For the prime-power and pole-centered terms, insert a logarithmic prime-power weight and integrate \(u\ge0\), as in the fixed test. Cut at \(U=8\lambda\) for sufficiently small \(L\). The shifted spectral estimate extends uniformly to \(0\le u\le U\). Indeed \(e^{-uLx}-1\) on normalized support changes the Fourier transform by a Schwartz convolution kernel with weighted norm \(O(UL)\) (use a fixed cutoff). The differential factor changes by at most \(UL\) in normalized frequency. The zero counting and weighted derivative bounds in the [uniform budget](grh_adaptive_signed_uniform_two_term_budget_20261210.md) give
\[
                  \sup_{0\le u\le U} E_L(g;u)
                    \le E_L(g;0)+O_{\mathcal F}(L^{-1}\lambda^2).
\]
Here the bound \(J+J_+=O(1)\) is used, and a central ordinate if present adds only a uniformly lower-order term. On GRH, the nontrivial zeros in the integrated explicit formula therefore cost at most this supremum after normalization by \(N^{3/2}\log N\).

For \(u\ge U\), integrate the arithmetic terms directly instead. After integrating \(p^{-ju}\), the absolute prime-power sum is at most \(O_{\mathcal F}(\|K\|_\infty N^{-1-U})\), since each integer specifies at most one prime power and the finite support is in \([N,e^L N]\). The continuum pole term with \(t^{-2-U}/\log t\) is bounded in the same way. Upon normalization their total is
\[
                        O_{\mathcal F}(L^{-2}2^{-U/2})=o(L^{-2})
\]
uniformly for all \(N\ge2\), using \(N^{1/2-U}\log N\ll 2^{-U/2}\).

The trivial zeros are cheaper than a bound using \(\|K\|_\infty\). At their transform arguments \(s=2+u+j\), \(j\ge0\), the base transform satisfies \(|B(s)|\le\|g\|_1\) because the support is nonnegative. Thus \(|M(s)|\le(1/2+u+j)\|g\|_1\). Sum the geometric \(N^{-j}\) and integrate \(N^{-u}(1/2+u+j)\) from zero to infinity. Their normalized cost is \(O_{\mathcal F}(J)\), uniformly down to \(N=2\).

## 2. An algebraic center that does not spend a derivative term

If \(\zeta\) is in the family, replace its deterministic continuum pole subtraction
\[
                   C(N)=\int_2^\infty
                    \frac{K(N/t)}{t^2\log t}\,dt
\]
by an algebraic number \(\widetilde C(N)\) with **certified** absolute error at most \(N^{-4}\). This can be defined without a prime or a zero oracle. For instance integrate over \([N,2N]\), since \(e^L<2\). Use a rational midpoint mesh, and a rational positive approximation to each logarithm in the denominator using a convergent atanh series with an explicit remainder. Evaluate \(K\) exactly at the rational mesh arguments. A finite rational upper bound for the derivative of the integrand is available directly from the piecewise algebraic exponential formulas for this fixed kernel, including its knots where \(K\) is continuously differentiable. Increase the number of nodes and precision until the error allowances total at most \(N^{-4}\). No running-time claim is made for that quadrature. With no zeta term, simply omit it.

Retain the rational lower approximation \(D_N\le\log N\) in the deterministic bias. Thus \(\lambda_L/(N^{3/2}D_N)\) dominates the normalization \(\lambda_L/(N^{3/2}\log N)\), and their fixed-\(L\) difference is \(O_L(N^{-2})\) or smaller. The certified centering error is uniformly \(O(1)\) after normalization. Therefore a positive rational bias strictly above
\[
       E_L(g;0)+O_{\mathcal F}(L^{-1}\lambda^2)+
                 O_{\mathcal F}(L^{-2}2^{-U/2})+O_{\mathcal F}(1)
\]
certifies negativity at **all** integers. For any explicit window, the zero-count comparison with the two continuum integrals gives a certified upper envelope of this order without needing a verified list of its high ordinates. Rational slack of one still leaves the same two asymptotic terms.

The continuum center cancels the pole exactly. At fixed \(L\), changing back from the new algebraic centers and rational log bias to the continuum version changes the test by \(O_L(N^{-2})\), so the [Landau argument](grh_fixed_arbitrarily_narrow_differential_window_20261210.md#4-converse-for-this-same-fixed-window) is unaffected. It still uses the same zero-free Mellin strip and the same real sign, not the numerical size of the positive bias. In particular, if some GRH hypothesis fails the test remains positive infinitely often.

Choosing the near-optimal safe signed profiles gives a certified bias with asymptotic
\[
          L^2\lambda_L=\alpha J_*\log(1/L)+\beta J_*+\alpha H_*+o(1).
\]
For the separately [safe PSD family](grh_safe_psd_beta_binomial_second_term_20261210.md) the explicit constants substitute instead. The proof shows why the spectral optimum is not just an eventual-\(N\) improvement: the error that previously depended on a large kernel derivative can be moved into an exactly specified algebraic approximation of a deterministic center.
