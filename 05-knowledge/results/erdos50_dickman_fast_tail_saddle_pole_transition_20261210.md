# The fast Dickman run has a Poisson saddle, a geometric tail, and a Gaussian crossover

December 10, 2026. Combine [the exact backward sum of geometrics](https://github.com/eliottcassidy2000/math/commit/853291b17c244a3a466b1c0ef905ccedc3b1797c), [the fast mod-Poisson correction](https://github.com/eliottcassidy2000/math/commit/fd0c027adb5dd0f6bdf5db9e3bfa410e2c64081c), and [the integer pole ladder](erdos50_dickman_integer_pole_ladder_and_mod_poisson_20261210.md). All limits below are at original odds \(\theta=1\). The three regimes concern the backward run *after* removing the one slow geometric with pole near 1.

Let \(N_a\) be this fast count and let \(\lambda=\log a\). Then:

* **Subcritical**: uniformly for integer n with \(r=n/\lambda\) in a compact subset of (0,2),
  \[
  \Pr(N_a=n)\sim e^{\gamma(1-r)}\Gamma(2-r)\,\Pr(\operatorname{Pois}(\lambda)=n).
  \]
* **Critical**: for \(n=\lfloor 2\lambda+x\sqrt{2\lambda}\rfloor\), fixed real x,
  \[
  \Pr(N_a=n)\sim e^{-\gamma}a\,2^{-n-1}\Phi(x),
  \]
  where \(\Phi\) is the standard Gaussian CDF.
* **Supercritical**: for \(n/\lambda\) in compact subsets of (2,\(\infty\)),
  \(\Pr(N_a=n)\sim e^{-\gamma}a\,2^{-n-1}\).

The second pole approaches 2 so quickly that it can be replaced by 2 on these count scales. In fact **each fixed fast pole \(R_m(a)\) approaches the corresponding integer m faster than any power of a**.

## Sharpening the pole ladder at every fixed integer

Let \(f_m\) be the density of the generalized Dickman sum of intensity \(m\,dx/x\) on (0,1]. The [Laplace transform](dickman_continuous_packing_fugacity_fractional_tail_20261210.md) implies
\[
 P_a(m)=e^{\gamma m} f_m^{(m-1)}(a)
\]
at large a, since multiplication of the transform by \(s^{m-1}\) is distributional differentiation of the zero extension of \(f_m\). Uniqueness of Laplace transforms applies to distributions supported in \([0,\infty)\); on the open region where the density is smooth enough this is an ordinary equality. To see decay, the Poisson sum has all exponential moments; its size-bias equation \(a f_m(a)=m\int_{a-1}^{a}f_m(v)\,dv\) gives pointwise exponential decay for every fixed exponent at large a. Differentiating gives \(a f_m'(a)=(m-1)f_m(a)-m f_m(a-1)\), and repeated differentiation gradually moves the smoothness threshold to the right and preserves superpolynomial decay. Thus \(P_a(m)=O_{m,K}(a^{-K})\) for each K.

In the notation of the pole-ladder proof, the compensated product is
\[
 F_a(t)=e^{-tS_a}\frac{P_a(1-t)}{\rho(a)(1+t u_1)},\qquad
 F_a(t)\longrightarrow e^{-\gamma t}/\Gamma(1+t)
\]
locally uniformly, with \(S_a=\log a+O(1/a)\) and \(\rho(a)u_1\sim e^\gamma/a\). At \(t=1-m\) for fixed \(m\ge2\), the prefactor relating \(F_a(1-m)\) to \(P_a(m)\) is \(O_m(a^m)\). Thus \(F_a(1-m)\) is superpolynomially small. The limiting real derivative there is nonzero and locally uniform derivative convergence keeps the derivative bounded away from zero on a short real interval. Its unique nearby zero is consequently \(O_{m,K}(a^{-K})\) from \(1-m\). This proves the sharper claim.

## Two readings of the same geometric factor

Write \(R=R_2(a)\), and remove the first *fast* geometric as well: \(N_a=G+Y_a\) with \(G\) independent and \(\Pr(G=k)=(1-1/R)R^{-k}\). The compensated-product limit gives
\[
 a^{1-z}\mathbb E[z^{N_a}]\longrightarrow e^{\gamma(1-z)}\Gamma(2-z)
\]
uniformly on compact subsets of \(|z|<2\): its inverse product limit has no poles in this open disk. Similarly, after removing the factor that vanishes at \(z=R\), locally uniform convergence across 2 and up to the next pole gives
\[
 a^{1-z}\mathbb E[z^{Y_a}]\longrightarrow e^{\gamma(1-z)}\Gamma(3-z)
 \qquad (|z|<3).
\]
Indeed the multiplier is \((R-z)/(R-1)\); division by the simple zero in the denominator is justified by holomorphic division and local uniform convergence, or by the Cauchy integral formula on a small circle around 2.

For the subcritical regime take the Cauchy contour \(z=r e^{it}\). On a compact r-band away from 0 and 2 the normalized analytic factor is bounded and converges uniformly. For \(|t|\le\lambda^{-2/5}\), the factor tends uniformly to its value at r, and the exponential part of the coefficient integral is \(e^{\lambda(r-1)}\exp(-n t^2/2+O(n|t|^3))\), after cancelling the linear phase \(nt\). Outside this arc the integrand is exponentially smaller by \(e^{-c\lambda^{1/5}}\) on the same contour. The identical Gaussian integral for the Poisson coefficient proves the first asymptotic.

For the critical and supercritical regimes use the exact convolution
\[
 \Pr(N_a=n)=(1-1/R)R^{-n}\,\mathbb E[R^{Y_a}]\,
                 \Pr_R(Y_a\le n),\qquad
 \Pr_R(Y_a=j)=\frac{R^j\Pr(Y_a=j)}{\mathbb E[R^{Y_a}]}.
\]
The analytic limit for \(Y_a\) at \(z=R\) gives \(\mathbb E[R^{Y_a}]\sim e^{-\gamma}a\), since \((R-2)\log a\to0\). Under the tilted law, the PGF is \(\mathbb E[(Rz)^{Y_a}]/\mathbb E[R^{Y_a}]\), with Poisson parameter \(R\lambda\) and an analytic factor near z=1 converging to a function with value one there. The characteristic-function argument gives a normal limit around \(R\lambda\) on scale \(\sqrt{R\lambda}\). Its CDF tends to \(\Phi(x)\) at the critical thresholds and to one for supercritical compact r-bands. Finally \(R^{-n}\sim2^{-n}\) uniformly for \(n=O(\log a)\) by the sharpened ladder. This yields the claimed crossover. The hard threshold is not where a new second moment appears: it is where exponential tilting of the fast count reaches the first surviving geometric pole.
