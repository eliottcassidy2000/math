# Erdős #50: the moving deficit saddle at power-of-log heights

Let \(T_P=\sum_{p>P}B_p\log(p/(p-1))\), where the \(B_p\) are independent with mean \(1/p\), and put \(L=\log P,\ \ell=\log L\). This continues the [squared-log-log lattice calculation](erdos50_integral_jump_theta_window_20261210.md) and the [marked staircase](erdos50_totient_all_fixed_saddles_and_marked_deficits_20261210.md). The [concurrent all-order simplex calculation](https://github.com/eliottcassidy2000/math/commit/f980ce35) and the [concurrent prime-sector transfer](https://github.com/eliottcassidy2000/math/commit/203b1bf1142d28e7763350a16a20b7373ce37139) give the same sector saddle for every fixed power of log-log height. Here it is extended up to every fixed sublinear power of the log itself, where the count saddle moves by a constant relative factor. It concerns the Bernoulli model, not the derivative problem.

## Result

Define, for small positive \(\theta\),
\[
 J(s)=\int_0^{1/2}\frac{e^{-sx}}{1-x}\,dx,\qquad
 -(\log J)'(s)=\theta,\qquad
 I(\theta)=s\theta-1+\log(J(s)/\theta).
\]
Fix \(0<a<1\). Suppose \(j/\ell^2\to\infty\), \(j\le L^a\), and \(j\) is integer. Set \(H=\ell+\log j\), and fix \(0<\delta<1/2\) so small that \(2a(1+\delta)<1+a\). Interpolate with the gamma function and write
\[
 W(r)=\frac{L^{-n}r^n}{\Gamma(n+1)^2}\exp(nI(r/n)),\qquad n=j+r .
\]
There is a unique maximizer \(\tau\) of \(W\) in \([(1-\delta)j/H,(1+\delta)j/H]\), with \(\tau\sim j/H\). Then
\[
 \Pr(PT_P>j)\sim \frac{\sqrt{2\pi j}}{H}W(\tau).
\]
Conditionally, the number of jumps above \(1/2\), minus \(j+\tau\) and divided by \(\sqrt j/H\), tends to a standard normal. In particular at \(j\sim L^\alpha\), \(0<\alpha\le a\), the optimum excess count is \(j/((1+\alpha)\ell)\), not \(j/\ell\). In this statement the jump may equivalently be compared with \(1/2\) in \(P/p\) units.

For each fixed order \(M\) the saddle exponent has an asymptotic expansion through degree \(M\), with remainder \(O_M(\theta^{M+1})\). Its first seven terms are
\[
 I(\theta)=\theta+\theta^2+2\theta^3+\frac{13}{2}\theta^4
      +30\theta^5+\frac{533}{3}\theta^6+1266\theta^7+O(\theta^8).
\]
Thus at \(j\sim c\ell^5\) the previously invisible fifth term multiplies the tail obtained with the quartic saddle by \(e^{30c}\). At \(j\sim c\ell^6\) the sixth term similarly multiplies the quintic answer by \(e^{533c/3}\). These factors compare each approximation evaluated at its own maximizer: the perturbing term is uniformly the claimed constant on every shrinking relative window about \(j/H\). At power-of-log heights no fixed truncation of the series is used; the integral defining \(I\) is kept.

## The exact moving tilt on a deficit simplex

Let \(r=n\theta\), \(n\to\infty,\ \theta\to0\). On the simplex \(\sum x_i\le r\) with \(0\le x_i\le1/2\), integrate the density \(\prod_i(1-x_i)^{-1}\). The answer is
\[
 \frac{J(s)^ne^{sr}}{s\sigma\sqrt{2\pi n}}(1+o(1)),
 \qquad \sigma^2=(\log J)''(s).
\]
Indeed, under the product density \(J(s)^{-1}e^{-sx}/(1-x)\), let \(S=\sum x_i\). The desired integral divided by \(J(s)^ne^{sr}\) is
\(\int_0^\infty e^{-sv}f_S(r-v)\,dv\). The density of \(sx_i\) converges in \(L^1\) and in all fixed moments to the unit exponential, by domination by \(C e^{-y}\) on \(0\le y\le s/2\). These densities have uniformly bounded total variation as functions on the real line (the interior derivative is bounded in \(L^1\), and the boundary jumps are bounded). The centered, standardized characteristic functions consequently have: a common quadratic bound \(1-ct^2\) near zero by bounded third moments; a common gap below 1 on each compact annulus by convergence; and an \(O(1/|t|)\) tail by integration by parts. Fourier inversion applied to the \(n\)th power, with the three regions split at a small constant and a sufficiently large constant, gives the uniform local CLT. In particular \(f_S(r-v)\sim 1/(\sigma\sqrt{2\pi n})\) uniformly for bounded \(sv\), and is globally \(O(1/(\sigma\sqrt n))\). Integrate against \(e^{-sv}\). This argument also gives an \(\mathrm{Exp}(1)\) limit for \(s(r-S)\) under the weighted simplex law.

The defining mean equation is strictly monotone and \(s\theta\to1,\ s\sigma\to1\). Stirling therefore rewrites the integral as \((r^n/n!)\exp(nI(\theta))(1+o(1))\). The same exponentially tilted upper bound allows \(x_i\le1-\eta\), where \(\eta=L^{-10}\), in every sector \((1-\delta)j/H\le r\le(1+\delta)j/H\). Indeed the extra one-coordinate integral over \(x\in(1/2,1-\eta]\) is at most \(e^{-s/2}\log(1/\eta)\); its ratio to \(J(s)\) is \(b\ll s e^{-s/2}\ell\). On the simplex there can be at most \(2r\) exceptional coordinates. For any set of \(k\le2r=o(n)\) of them, condition on their values under the tilted product measure. The sum of the remaining \(n-k\) regular coordinates still has density globally bounded by \(C/(\sigma\sqrt n)\) by the same local CLT; integrating the slack damper gives \(C/(s\sigma\sqrt n)\), uniformly in the exceptional values. Hence the difference divided by the regular integral is \(O((1+b)^n-1)\), without a loss of \(\sqrt n\). Here \(s\ge H/(1+\delta)+O(1)\), so
\[
 nb\ll \ell^2 j^{1-1/(2(1+\delta))} L^{-1/(2(1+\delta))}=o(1)
\]
by the choice of \(\delta\). This bound is relative to the correctly tilted integral even when the higher exponent corrections are large.

## Coefficient rule

Write \(h=1/s\) and \(F(h)=\sum_{k\ge0}k!h^k\) as a formal series only. Expanding \((1-x)^{-1}\) under the regular integral gives \(J(s)\sim hF(h)\) at every fixed order, also after any fixed number of \(s\)-derivatives (integration inserts powers of \(x\)). The mean equation becomes the formal reversion rule
\[
 \theta=h+h^2F'(h)/F(h).
\]
The derivative of \(I\) is exactly \(1/h-1/\theta\); integrate the regular formal series for this difference with \(I(0)=0\). For replay, the reversion begins
\[
 h=\theta-\theta^2-\theta^3-3\theta^4-15\theta^5
      -97\theta^6-745\theta^7-6539\theta^8+O(\theta^9).
\]
Multiplying the series for \(\theta/h\) and \(h/\theta\) gives 1, and yields the displayed coefficients. This is an asymptotic rule, not convergence of the factorial series.

## Transfer and concentration of the prime count

Discard jumps with \(P/p<\eta=L^{-10}\). The exponential-moment estimate of the marked staircase bounds the discarded sum exceeding \(L^{-4}\) by \(\exp(-\Omega(L^6))\). On the eventual active range \(n=O(j)\), replacing log jumps by \(P/p\) costs \(O(n/P)\). The \(L^{-30}\) grid and effective prime number theorem replace the ordered odds by the product of \(du/(Lu)\) with relative error \(1+O(n\ell/L)+o(1)\), uniformly even at \(n=O(L^a)\); the error term from the effective PNT is \(\ll nL^{O(1)}e^{-c\sqrt L}\). Summed over at most \(O(j)\) possible counts, duplicate indices have absolute error \(P^{-1}\exp(O(j\ell))\). These errors are negligible against the central weight \(\exp(-O(j\ell))\). Shifting \(r\) by \(O(L^{-4}+nL^{-30})\) leaves the regular central formula unchanged: the derivative of \(sr+n\log J(s)\) with respect to \(r\) is \(s=O(\ell)\), and the prefactor tends uniformly to the same Stirling normalization. The factorial \(1/n!\) for ordering the odds then produces \(W\). This argument uses the total visible count; the bad-face bound shows that, in its central range, no visible jump at most \(1/2\) occurs with significant conditional probability.

Set \(r_0=\lfloor j/H\rfloor\), so \(r_0\to\infty\). Above \(D r_0\log\ell\) extra visible jumps the factorial-moment bound with mean \(O(\ell/L)\) beats the single central sector \(r_0\) by \(\exp(-\Omega(j\log\ell))\) for \(D\) large: at \(n=j+r_0\) the unconditional count bound loses only \(O(j\log\ell)\) against the sector weight, since \(n/r_0\asymp H\), while each further hit costs at least \(\ell-O(\log\ell)\). Counts \(k<j\) are impossible off the discarded-sum error, and \(k=j\) requires total deficit \(O(L^{-4})\), costing \(\exp(-4j\ell+O(j))\) in addition to ordering and intensity.

The remaining noncentral range needs a different bound from the low-face binomial estimate at polylog-log height. For \(1\le r\le D r_0\log\ell\), put \(s=n/r\) and use the exponential upper bound on the **whole** truncated simplex:
\[
 I_{\rm full}\le e^{sr}\left(J(s)+10\ell e^{-s/2}\right)^n.
\]
Uniformly here \(s\gg\ell/\log\ell\) and \(s\le O(j)\). Since \(s\ell e^{-s/2}\) decreases for \(s\ge2\), its supremum on this range is \(o(1)\), and the logarithmic error from the low faces is \(o(j)\) even when their *relative* contribution need not be small. Moreover \(J(s)=s^{-1}(1+O(1/s))\); Stirling bounds the logarithm of the displayed expression by \(\log(r^n/n!)+O(r+\log n)+o(j)\). The same bound holds with \(r+O(L^{-4})\) in the integral, since \(sL^{-4}=o(1)\). After multiplying by \(L^{-n}/n!\), its log ratio to the central sector at \(r_0\) is at most
\[
 -(r-r_0)H+j\log(r/r_0)+O((r+r_0)\log\ell)+o(j).
\]
For example, expand \(n\log r\) as \(j\log r+r\log j+r\log(r/j)\), and use the mean-value bound \(\log\Gamma(n+1)-\log\Gamma(j+r_0+1)=(r-r_0)\log j+O((r+r_0)^2/j)\); the bound on \(r\log(r/j)\) follows by maximizing \(x|\log x|\) or comparing with \(r_0\) at \(r\le r_0\). Outside \([(1-\delta)j/H,(1+\delta)j/H]\) the displayed main terms lose \(\Omega(j)\) for bounded \(r/r_0\), and \(\Omega(rH)\) for large \(r/r_0\). The errors and the number of remaining sectors are negligible.

Finally, on the central interval, \(f=\log W\) satisfies
\[
 f'=j/r-H+O(\log\ell),\qquad
 f''=-(1+o(1))j/r^2,\qquad f'''=O(j/r^3).
\]
Differentiate the gamma factors and use bounded derivatives of \(I\) near zero, given by the differentiated Laplace expansion. The signs at the ends and strict concavity give \(\tau\). On the scale \(\sqrt j/H\), Taylor's cubic remainder is \(O(j^{-1/2})\) on bounded windows and the quadratic envelope controls their complements. The lattice spacing on that scale tends to zero. Summation gives the stated prefactor and Gaussian law.

The extra range takes two different uses of the same tilt: a relative local limit theorem in the central zone, and a crude full-simplex exponential bound outside it. The second bound avoids paying an artificial factorial selection bill for all low jumps.
