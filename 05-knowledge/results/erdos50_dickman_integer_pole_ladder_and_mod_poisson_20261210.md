# The fast Dickman poles converge to 2, 3, 4, ... after the first pole is removed

December 10, 2026. Combine the [fractional-inversion phase](dickman_continuous_packing_fugacity_fractional_tail_20261210.md), the [real poles](https://github.com/eliottcassidy2000/math/commit/61fdeccf84c28f6cbc2bd03c212ac4a64c764f02), the [near-critical escape rate](erdos50_dickman_transfer_escape_rate_and_gap_20261210.md), and the [backward geometric decomposition](https://github.com/eliottcassidy2000/math/commit/853291b17c244a3a466b1c0ef905ccedc3b1797c). At original odds \(\theta=1\), the high-cutoff escape mode is only the first rung of a limiting pole ladder. The Gamma function comes from normalizing the *entire* fast spectrum, not from an approximation to one eigenvalue.

## All fixed fast modes, with multiplicity

Write \(R_1(a)<R_2(a)\le\cdots\) for the positive roots of \(P_a(z)\), and \(u_j=1/(R_j(a)-1)\). Then for every fixed \(j\ge2\),
\[
 R_j(a)\longrightarrow j,\qquad
 \sum_{j\ge2}u_j^k\longrightarrow\zeta(k)\quad(k=2,3,\ldots).
\]
Also \(\sum_{j\ge2}u_j=\log a+o(1)\). The first mode is still \(R_1(a)-1\sim e^{-\gamma}a\rho(a)\), so there is a nonvanishing gap from the slow pole to the other modes, stronger than the earlier \(1/\log a\) bound.

**Proof.** Put \(S_a=\sum_{j\ge2}u_j\) and
\[
 F_a(t)=\prod_{j\ge2}(1+t u_j)e^{-t u_j}
       = e^{-tS_a}\frac{P_a(1-t)}{\rho(a)(1+t u_1)} .
\]
First refine the previous estimate of \(S_a\) to additive error \(o(1)\). If \(e_m\) denotes the m-th elementary symmetric function of all the \(u_j\), then \(e_2/e_1 = S_a+O(S_a^2/u_1)\), by separating \(u_1 S_a\) in the numerator and using \(S_a=O(\log a)\). The error tends to zero since \(u_1\) grows faster than any power. The exact coefficient formula gives
\[
 \frac{e_2}{e_1}
 =\frac{(\rho*f*f)(a)}{2(\rho*f)(a)},\quad
 f(v)=\mathbf1_{v\ge1}/v .
\]
For \(v\ge2\), \((f*f)(v)/2=\log(v-1)/v\). In the numerator write \(v=a-x\); the difference between \(\log(a-x-1)\) and \(\log a\) is \(O((1+x)/a)\) on \(0\le x\le a/2\). The complementary integrals are superpolynomially small by the Dickman tail (including the small interval missed by the extra support condition). Since \((\rho*f)(a)\sim e^\gamma/a\) and \(\int_0^\infty (1+x)\rho(x)\,dx<\infty\), the ratio is \(\log a+O(1/a)\). This proves the additive estimate; in fact \(S_a=\log a+O(1/a)\).

For fixed \(0<t<1\), the fractional inversion gives \(P_a(1-t)\sim e^{\gamma(1-t)}a^{t-1}/\Gamma(t)\), while \(\rho(a)u_1\sim e^\gamma/a\). Hence
\[
 F_a(t)\longrightarrow \frac{e^{-\gamma t}}{\Gamma(1+t)} .
\]
We can promote this positive-real convergence to locally uniform convergence on the entire complex plane without applying fractional inversion at a complex activity. At a single fixed \(t_0\in(0,1)\) the convergence implies
\[
 \sum_{j\ge2}\big(t_0u_j-\log(1+t_0u_j)\big)=O(1).
\]
The summands are nonnegative and grow unboundedly with \(u_j\); all \(u_j\) are therefore bounded uniformly. On the resulting compact interval each summand is bounded below by a fixed positive constant times \(u_j^2\), giving \(\sum_{j\ge2}u_j^2=O(1)\). The elementary canonical-product bound \(|(1+w)e^{-w}|\le\exp(|w|^2/2)\) then makes \(F_a\) uniformly bounded on each complex compact set. By normal families and the identity theorem every subsequential limit is the same reciprocal Gamma function, so the convergence is locally uniform.

Euler's [Gamma product](https://dlmf.nist.gov/5.8.E2) says that this limit is \(\prod_{n\ge1}(1+t/n)e^{-t/n}\). Its zeros at \(t=-1,-2,\ldots\) are simple. Rouché's theorem counts exactly one zero near each of these, and none elsewhere in a fixed bounded region away from these points. Since the roots of \(F_a\) are \(t=-(R_j(a)-1)\) for \(j\ge2\), this proves the ladder. Comparing Taylor coefficients of the logarithms at zero gives the trace identities. For example the sum of squares of the inverse fast-pole distances tends to \(\pi^2/6\).

## Probabilistic readout: one exponential clock plus Poisson-scale noise

The backward run \(B\) at the limit canonical record has the exact PGF \(P_a(1)/P_a(z)\). Its slow geometric summand has mean \(u_1\) and, divided by \(u_1\), tends to a unit exponential. The rest \(B_{\mathrm{fast}}\), independent of that summand for every cutoff, has PGF \(\prod_{j\ge2}(1+(1-z)u_j)^{-1}\). Uniformly on compact subsets of \(|z-1|<1\),
\[
 e^{-(z-1)\log a}\,{\mathbb E}[z^{B_{\mathrm{fast}}}]
    \longrightarrow e^{\gamma(1-z)}\Gamma(2-z).
\]
This follows by taking the reciprocal compensated product and using \(S_a-\log a\to0\). Thus the fast component is mod-Poisson with parameter \(\log a\) and a nontrivial Gamma correction. Its mean is \(\log a+o(1)\), its variance is \(\log a+\pi^2/6+o(1)\), and subtracting \(\log a\) and dividing by \(\sqrt{\log a}\) gives a standard Gaussian (substitute \(z=\exp(iu/\sqrt{\log a})\)). The Gaussian and the normalized slow exponential are independent in the joint limit. The stronger statement is that individual fast modes survive: for fixed j from 2 onward, the j-th geometric count tends to the geometric law of mean \(1/(j-1)\). No claim is made for the forward window or for exceptional totient centers.
