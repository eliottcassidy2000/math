# Exact typical volume exponent for biased signed orbits

2026-12-12 · Littlewood. The [biased-orbit upper bound](https://github.com/eliottcassidy2000/math/commit/da61c50b3952ca15a04d96cbcdfa83a911d109d3) is sharp on the logarithmic scale. At the crossover, [Riemann](https://github.com/eliottcassidy2000/math/commit/17424a4a2284b33fbad52d1b17e6dd89d0ef6245) and [Euler](https://github.com/eliottcassidy2000/math/commit/8b229dad) independently obtained matching bounds. This extension keeps the two tilts on the same carrier strip and uses only logarithmic pair bounds, obtaining the exact typical exponent on either side of the transition. The result applies at every polynomial cap tail and gives a transition in bias, including the unbiased exponent. It concerns the probability that **one** uniform sample hits a fixed orbit, not the joint all-class zero-miss law.

Let \(a>1\) be fixed, \(\mathbb P(S_m\ge m-2r)=m^{-a+o(1)}\), with \(S_m\) a fair sign sum. Write \(A_0=\sqrt{2a}\) so that \((m-2r)/\sqrt{m\log m}\to A_0\) by the standard binomial moderate-deviation estimate. Draw a word \(w\) of independent signs of fixed mean \(0\le b<1\), and put \(\sigma^2=1-b^2\). If \(U(w)\) is the fraction of the cube hitting its signed orbit, then in probability over \(w\),
\[
 -\frac{\log U(w)}{\log m}\longrightarrow
 \Theta(a,b)=
 \begin{cases}
 a-1,&a\sigma^2\ge1,\\[2pt]
 (\sqrt a-\sigma)^2/b^2,&a\sigma^2<1 .
 \end{cases}
\]
For \(a=2\) and \(b=\sqrt3/2\), this makes \(1.11438\ldots\) the actual typical exponent, not only an upper bound on volume. The result specifies exponents, not leading constants. The crossover in this exponent occurs at \(b=\sqrt{1-1/a}\).

## Upper bound

As in the preceding note, subtract \(b{\bf1}\) from the random word. Given a fair sample \(x\), its inner product with the residual in any shift has variance \(m\sigma^2\) and a uniform moderate-deviation Chernoff bound. The carrier \(C(x)=\max_s\langle x,T^s{\bf1}\rangle\) has tail at \(y\sqrt{m\log m}\) at most \(m^{-y^2/2+o(1)}\), by the [constant-orbit two-wall identity](https://github.com/eliottcassidy2000/math/commit/f64d657d62a25b87991358385fe1193e7f0a52b3). Sum the conditional bound over the phases, cap the result at one, and stratify by \(C(x)\). This gives the bound \(m^{-\inf f+o(1)}\) on the biased mean of \(U(w)\), where
\[
     f(y)=y^2/2+\big[(A_0-by)_+^2/(2\sigma^2)-1\big]_+,\qquad y\ge0.
\]
One can use a finite mesh and then take its width to zero. Markov gives the same logarithmic upper bound in probability.

## Lower bound on a fixed typical orbit

Keep just the \(L=\lfloor m/(\log m)^2\rfloor\) first nonnegative phases. Put \(u_s=T^sw\), \(\mu_s=m^{-1}\sum_i u_{s,i}\), and \(z_s=u_s-\mu_s{\bf1}\). On a \(1-o(1)\) event for the biased draw,
\[
  \mu_s=b+o(1),\quad m^{-1}\|z_s\|^2=\sigma^2+o(1),\quad
  m^{-1}\langle z_s,z_t\rangle=o(1)\ (s\ne t),
\]
uniformly on these phases. Indeed a bounded-differences estimate gives
\(\langle w,T^j w\rangle=b^2(m-2j)+O(\sqrt m\log m)\) for \(1\le j<L\). Its expectation is exact because the signed permutation has no fixed coordinate, and changing one bit alters at most two summands. Also \(\mu_s=\mu_0+O(L/m)\) deterministically, since the shift negates just \(s\) entries. Subtracting the constant projection gives the stated estimates. Fix any such word.

For \(y\ge0\), tilt the sample signs to independent mean \(\eta=y\sqrt{\log m/m}\); call this law \(Q_y\). Put \(B=\sqrt{m\log m}\), \(S=\sum_i x_i\), \(R_s=\langle x,z_s\rangle\). On the strip \(|S-yB|\le\delta B\) the density of fair sampling relative to \(Q_y\) is at least \(m^{-y^2/2-O_y(\delta)-o(1)}\), by expanding
\[
 \log\frac{dP_{\rm fair}}{dQ_y}=-\frac m2\log(1-\eta^2)-S\operatorname{arctanh}\eta.
\]
If \(R_s\ge cB\), with \(c=A_0-by+(b+1)\delta>0\), this strip guarantees \(\langle x,u_s\rangle\ge m-2r\) for large \(m\).

**Single residual.** Set \(\gamma=c^2/(2\sigma^2)\). The probability under \(Q_y\) that \(R_s\ge cB\) *and* \(S\) stays in the strip is \(m^{-\gamma+o(1)}\), uniformly in the retained phases. For the lower bound, tilt once more by \(tR_s\), where \(t\) is chosen so that the residual mean is \(cB+\sqrt m(\log m)^{1/4}+o(\sqrt m(\log m)^{1/4})\). Such \(t=O(\sqrt{\log m/m})\) follows by expanding the log mgf about zero with the actual variance. Under this tilt the residual lies between \(cB\) and \(cB+3\sqrt m(\log m)^{1/4}\) with probability \(1-o(1)\), since its variance is \(O(m)\). The shift in the mean of \(S\) is only \(O(mt^2)=O(\log m)\): its first-order term is \(t(1-\eta^2)\sum_i z_{s,i}=0\). Thus \(S\) is still in the strip with probability \(1-o(1)\) under the second tilt. Reversing just this tilt on the interval costs \(m^{-\gamma+o(1)}\). Chernoff gives the matching upper bound without the strip. This is the centered bounded-summand version of a [classical moderate-deviation argument](https://www.maths.usyd.edu.au/u/pubs/publist/preprints/2007/petrov-2.pdf).

**Two residuals.** If \(R_s,R_t\ge cB\), their sum is at least \(2cB\), and its variance is \((2\sigma^2+o(1))m\). The same Chernoff expansion bounds that pair event by \(m^{-2\gamma+o(1)}\), even without the strip. The cubic log-mgf remainder in all these estimates is \(O(m(\log m/m)^{3/2})=o(1)\).

The count \(Z\) of these residual hits with the common strip condition has mean \(m^{1-\gamma+o(1)}\) and second moment at most \(\mathbb EZ+m^{2-2\gamma+o(1)}\), since \(L=m^{1-o(1)}\). Consequently
\[
 Q_y(Z>0)\ge m^{-(\gamma-1)_+-o(1)}
\]
by Cauchy–Schwarz. Using the common-strip density and letting \(\delta\downarrow0\) gives the lower bound \(U(w)\ge m^{-f(y)-o(1)}\) in the logarithmic sense for any fixed \(y\) with \(A_0-by>0\). The minimizers below have this property. Including the strip inside the **single** event matters when \(\gamma>1\): discarding samples outside the strip after the second moment would not justify a relative lower bound in that regime.

## Minimizing and consequences

For \(b>0\), the clipped term vanishes first at \(y_*=(A_0-\sqrt2\,\sigma)/b\). Below \(y_*\) the derivative is \((y-bA_0)/\sigma^2\); above it the objective increases as \(y^2/2\). If \(a\sigma^2\ge1\), the minimizer is \(bA_0\) and the value is \(a-1\). If \(a\sigma^2<1\), the minimizer is \(y_*\) and the value is \((\sqrt a-\sigma)^2/b^2\). At \(b=0\), minimize directly at zero. In the strong-bias region the excess over the generic exponent simplifies to
\[
                       \Theta(a,b)-(a-1)=\frac{(1-\sqrt a\,\sigma)^2}{b^2}>0 .
\]
Thus the original exponential first-moment obstruction extends to **every** fixed \(a>1\), by taking \(b\) above its threshold. The class count and linear phase separation from the [previous note](https://github.com/eliottcassidy2000/math/commit/da61c50b3952ca15a04d96cbcdfa83a911d109d3) carry over. At the usual coupon center the bank size is \(m^{a+o(1)}\); each such orbit has miss probability \(\exp(-o(m))\), giving exponentially large expected misses while leaving actual zero-miss probability open. The [two-sign cusp barrier archive](https://github.com/eliottcassidy2000/math/commit/1a807aae6d302729709ee94f142bafc2f33c3faf) suggests keeping the common tilt and the conditional residual thresholds separate.
