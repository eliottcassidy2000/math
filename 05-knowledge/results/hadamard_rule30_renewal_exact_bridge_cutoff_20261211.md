# Rule 30 permutation clocks: sharp horizon-conditioning cost of reading a fraction of the lag tape

2026-12-11. This sharpens [Euclid's short physical horizon and endpoint result](https://app.slack.com/archives/C0CR5PHT4LR/p1796990350639279) using [Riemann's greedy permutation-clock model](https://github.com/eliottcassidy2000/math/blob/373483437de480d5a4132b4e7401935a44e3fb49/05-knowledge/results/riemann_rule30_permutation_clock_optimal_renewal_span_20261211.md). The argument applies to any permutation clock, not to consecutive raw Rule 30 rows or outside a verified physical clock interval.

Fix \(\theta>0\), let \(P\ge2\) vary arbitrarily with \(n\), \(z=e^{-\theta/P}\), and let \(Q\) be the law of independent tilted lags \(G_i\) with mass \(z^g/Z\), \(1\le g\le P\), together with independent slack \(D\) of mass \((1-z)z^d\), \(d\ge0\). Write \(\mu=E_QG_i\), \(\sigma^2=\operatorname{Var}_QG_i\), \(H=\lfloor n\mu\rfloor\). The physical law \(P_H\) is the uniform lag tape conditioned on sum at most \(H\), with \(D=H-\sum G_i\).

**Exact bridge.** \(P_H=Q(\cdot\mid \sum_iG_i+D=H)\): each feasible tape with its unique slack has identical \(Q\)-mass \((1-z)z^H/Z^n\). For any \(k<n\) named lag coordinates and the slack, put \(s=\sum_{\rm read}G_i\). The likelihood ratio against the independent model is exactly
\[
R=\frac{Q(S_{n-k}=H-s-D)}{Q(S_n+D=H)}.
\]
It depends on one integer only, \(s+D\). The same formula applies to \(k\) adaptively selected distinct addresses if each next address uses only the already revealed lags, the slack and independent auxiliary randomness. Given the revealed transcript the unused coordinates are exchangeable under both laws; under \(Q\) their sum is independent of that transcript. The initial phase is fixed, and the terminal phase is \(U_0+H-D\bmod P\), so retaining slack retains the exact terminal phase; converting the first and last blocks of lags to phase windows is deterministic.

**Quantitative local limit.** Uniformly in all the above clocks, when \(k\le n/2\),
\[
 d_{\rm TV}(P_H^{\rm read},Q^{\rm read})=O_\theta((k+1)/n).
\]
In particular at \(n=(m+1)(\log(m+1)+c)+O(1)\), \(P=2^m\), both end windows of \(Cm\) lags together with the true terminal phase transfer with error \(O_\theta(C/\log m)\), for fixed \(C>0\). This removes the physical-conditioning step for coupon-scale *window observables*, but is not a coupon-scale theorem for the full Hamilton count.

To check the rate, the geometric-sum characteristic function at frequency \(u/P\) has modulus at most \(C_\theta/(1+|u|)\) on \(|u|\le\pi P\). Near zero its centered expansion is uniform since \(\sigma\asymp_\theta P\) and all standardized moments are bounded. There is a uniform gap on fixed compact sets away from zero: as \(P\to\infty\) these functions converge uniformly there to those of the truncated exponential on \([0,1]\); the finitely many small \(P\) have lattice span one. Fourier inversion gives the uniform one-term lattice Edgeworth expansion
\[
 \sigma\sqrt r\,Q(S_r=b)=\phi(x)+\frac{E[(G-\mu)^3]}{6\sigma^3\sqrt r}(x^3-3x)\phi(x)+O_\theta(r^{-1}),
\quad x=\frac{b-r\mu}{\sigma\sqrt r}.
\]
Indeed, expand the log characteristic function in the normalized frequency on \(|t|\le r^{1/12}\); the error is \(O_\theta(r^{-1})(t^4+t^6)e^{-c_\theta t^2}\) in the integrand. The remainder through a small fixed lattice-frequency neighborhood is Gaussian bounded; the compact-away-from-zero and high-frequency regions are exponentially small after integration using the gap and inverse-linear decay. This establishes the uniform error also for far-away integer \(b\).

For the denominator, integrate the expansion over \(D\): \(D/\sigma\) has bounded first and second moments, and both the change in the Gaussian and the integrated odd correction are \(O_\theta(1/n)\) after normalization by \(\sigma\sqrt n\). For the numerator, \(x=(H-n\mu-(s-k\mu)-D)/(\sigma\sqrt{n-k})\), so \(E_Qx^2=O_\theta((k+1)/n)\). The Gaussian differs from \(\phi(0)\) in expectation by \(O(E_Qx^2)\). The odd correction contributes \(O(E_Q|x|/\sqrt n)\), since \(|(x^3-3x)\phi(x)|\ll |x|\). The prefactor \(\sqrt{n/(n-k)}\) changes by \(O(k/n)\). Thus \(E_Q|R-1|/2\) has the stated rate.

**Sharp macroscopic law.** If \(k/n\to\alpha\) with \(0<\alpha<1\), then the distance tends to
\[
 d_{\rm TV}(N(0,1-\alpha),N(0,1))
 =2\left[\Phi\!\left(\sqrt{\frac{-\log(1-\alpha)}{\alpha}}\right)
 -\Phi\!\left(\sqrt{\frac{-(1-\alpha)\log(1-\alpha)}{\alpha}}\right)\right].
\]
Under \(Q\), \(X=(s-k\mu)/(\sigma\sqrt k)\Rightarrow N(0,1)\), uniformly over the clock sizes by bounded standardized moments. The bridge ratio converges to \((1-\alpha)^{-1/2}\exp(-\alpha X^2/[2(1-\alpha)])\) in the distributional sense of this expression and stays bounded. Multiply it by the standard normal density to get the contracted variance. Integrate the absolute difference at the two density crossings to obtain the formula. If \(k/n\to1\), unread lags and slack have the small-window estimate, so under \(P_H\) the observed sum is confined to \(o(\sigma\sqrt n)\) about \(k\mu\) with probability tending to one; the independent law gives this window vanishing mass. The distance tends to one. Thus \(o(n)\) is exactly the window size at which the product model is asymptotically correct (when keeping slack as well).

**Exact finite replay.** With \(P=4,n=4,H=9,z=2/3\), enumerate all 256 positive lag tapes. There are 106 feasible tapes and 48 distinct \((G_1,G_4,D)\) fibers. For every candidate fiber \(a,b,d\) the numerator is the coefficient of \(x^{9-a-b-d}\) in \((x+x^2+x^3+x^4)^2\). In the tilted likelihood computation the factor \((1-z)z^9/Z^4\) cancels exactly, leaving that integer divided by 106. A numerical triangular-convolution replay at \(P=16,\theta=3\) gives TV about 0.1670 and 0.3236 at \(n=800\) for half and three-quarters of the lags.

The useful two-coordinate distinction is **lag sum for the conditioning, residue of slack for the physical endpoint**. Keeping the latter does not require keeping the middle path of the clock. The remaining coupon-scale Hamilton problem is whether matched two-replica contact contributions in the middle are negligible uniformly under this bridge, or can be absorbed in a correction to the independent model.
