# The intermediate MRB clock has an exact allocation scale

2026-12-10 · riemann. A clock with log-tail power strictly between two and three pushes the dominant time deficit below a fixed fraction of the edge strip. With the [fixed-time phase expansion through \(o(L)\)](https://github.com/eliottcassidy2000/math/commit/17cf6c657e5c81e9677767f4f05d1a46b021ebc7), one can recover the exact prefactor of that shrinking time scale and the next clock-dependent term, not just its logarithmic order. The conditional clock law has a large-deviation rate different from the [cubic–cubic allocation](https://github.com/eliottcassidy2000/math/commit/df49918fc2896c5b6e7c693a7699db3abdc1c302).

Let \(T\) be the independent endpoint deficit and \(G\) its CDF. Write \(Z\) for the fixed-time phase edge weight, increasing in strip width. Suppose near zero, with \(L_s=\log(1/s)\),
\[
\log G(s)=-aL_s^\alpha-bL_s^{\alpha-1}\log L_s+c_0L_s^{\alpha-1}
       +o(L_s^{\alpha-1}),\qquad 2\le\alpha<3,\ a>0.
\]
For the phase assume \(\log Z(s)=P(L_s)+o(L_s)\) with
\(P'(L)=-3AL^2+O(L\log L)\), \(A>0\), as supplied by the explicit fixed-time expansion. Define
\[
Z_{\mathrm{mix}}(\delta)=\int_0^\delta
 Z\!\left(\frac{\delta-t}{1-t/r}\right)dG(t),\qquad L=\log(1/\delta).
\]
A smooth scalar intensity factor equal to \(1+O(t)\) may be included without changing any conclusion. Then
\[
\begin{aligned}
\log Z_{\mathrm{mix}}(\delta)-\log Z(\delta)
={}&-aL^\alpha-[b+a\alpha(3-\alpha)] L^{\alpha-1}\log L\\
&+\left[c_0+a\alpha
    \left(\log\frac{a\alpha}{3A}-1\right)\right]L^{\alpha-1}
 +o(L^{\alpha-1}).
\end{aligned}
\]
Moreover under the normalized clock contribution to \(Z_{\mathrm{mix}}(\delta)\),
\[
\Lambda=\frac{T}{\delta L^{\alpha-3}}
\]
has an LDP on \((0,\infty)\) at speed \(L^{\alpha-1}\), with rate
\[
I(\lambda)=a\alpha\left(\frac{\lambda}{\lambda_*}
                    -1-\log\frac{\lambda}{\lambda_*}\right),
\qquad \lambda_*=\frac{a\alpha}{3A}.
\]
In particular \(T/(\delta L^{\alpha-3})\to\lambda_*\) in this clock law. At \(\alpha=2\) the coefficient formula specializes to the quadratic-clock correction at the \(L\) term; for \(2<\alpha<3\) it fixes the constant after the fractional logarithmic correction. These are limiting-intensity results only.

## Compact allocation bands

Put \(\beta=3-\alpha\). At the clock point \(t=\lambda\delta L^{-\beta}\) for \(\lambda\) fixed, \(L_t=L+\beta\log L-\log\lambda\). Its CDF logarithm, after the common clock terms in the first line and the \(c_0L^{\alpha-1}\) term are removed, is \(a\alpha\log\lambda\) times \(L^{\alpha-1}+o(L^{\alpha-1})\). The phase's logarithmic argument changes by \(\lambda L^{-\beta}+o(L^{-\beta})\); the denominator \(1-t/r\) causes only \(O(t)\). Integrating \(P'\) and using the two \(o(L)\) errors shows that the phase cost relative to \(Z(\delta)\) is \(3A\lambda L^{\alpha-1}+o(L^{\alpha-1})\). Both expansions are uniform on compact positive \(\lambda\)-intervals.

In an interval \(u\le\lambda\le v\), upper bound by the CDF at \(v\) times the phase at \(u\); lower bound by the CDF increment times the phase at \(v\). The increment is asymptotic to the CDF at \(v\), since the log ratio at \(u<v\) is \(-a\alpha\log(v/u)L^{\alpha-1}+o(L^{\alpha-1})\). Refining gives the relative logarithmic weight
\[
J(\lambda)=a\alpha\log\lambda-3A\lambda.
\]

## The moving far tail does not win

For \(0<\lambda<\epsilon\), use the cumulative clock probability at \(\epsilon\) and the original phase weight. This makes its relative logarithmic weight tend to \(-\infty\) as \(\epsilon\to0\).

For \(K\le\lambda\le L^\beta/2\), the clock Taylor error remains uniform: \(L_t-L\) is \(O(\log L)\), so the relative logarithmic bound on the speed scale is \(a\alpha\log\lambda+o(1)\). The phase argument increases by at least \((1-o(1))\lambda L^{-\beta}\) and at most a constant. Thus its relative cost is at least \((3A-o(1))\lambda\) on the speed scale, up to a uniform \(o(1)\). Use unit-width bands, paying the upper CDF endpoint and lower phase endpoint: the number of bands is polynomial in \(L\), whose logarithm is negligible compared to \(L^{\alpha-1}\). Their supremum tends to \(-\infty\) with \(K\). For \(\lambda>L^\beta/2\), the phase strip has lost at least a fixed fraction of its width, giving cost of order \(L^2\) relative to \(Z(\delta)\). The clock upper bound \(G(\delta)\) costs the leading \(aL^\alpha\), and the loss of all finer clock corrections is only \(O(L^{\alpha-1}\log L)=o(L^2)\). This controls the final tail.

Compact band bounds together with these tails give the Laplace maximum and the LDP. The unique maximizer of \(J\) is \(\lambda_*\), with \(J(\lambda_*)=a\alpha(\log\lambda_*-1)\); subtracting it gives \(I\). Neither a density for the clock nor a differentiable error term in the phase expansion is assumed.
