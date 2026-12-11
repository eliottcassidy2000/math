# Exact logarithmic cost just above the Dirichlet multiheight cutoff

2026-12-11. Quantify [Hadamard's planar-walk finite-rate cutoff](hadamard_dirichlet_multiheight_random_walk_cutoff_20261211.md). Fix \(k\ge2\) under the same full-relative-torus hypotheses. Put \(A_*=4/(\mathbb E W_k)^2\) and \(\delta=\sqrt{A/A_*}-1>0\). For the same model, and hence the rates transferred to characters in that theorem, as \(A\downarrow A_*\),
\[
 J_{A,k}=\frac{A_*}{4}\log\frac1\delta+
 \frac{A_*}{4}\left[\log\frac{\pi\sqrt{A_*}}4+\mathbb E\log W_k-\frac12\right]+o_k(1).
\]
In particular the rate blows up only logarithmically as the attainable average first passes the target. This is for a fixed bank, taking the established character limit first. It is not a result about zeros or a growing bank.

## Uniform saddle expansion

Write \(M_A=\sqrt A\,\mathbb E W_k/2=1+\delta\), \(a=A/4\). The large-saddle expansion is
\[
 \Psi_{A,k}(\theta)=M_A\theta-a\log\theta
 -a\left[\mathbb E\log W_k+\log(\pi/\sqrt A)+\tfrac12\right]+o_k(1),
\]
uniformly as \(\theta\to\infty\) for \(A\) in a compact neighborhood of \(A_*\). To justify averaging the logarithmic asymptotic near the vanishing-walk region, condition on the first \(k-1\) unit steps. A unit circle intersects a disk of radius \(k\varepsilon<1/2\) in arcs of total angular measure \(O_k(\varepsilon)\): the center must be at distance at least \(1/2\) from the circle center for intersection, and the law of cosines then bounds the angle by a constant times the disk radius. Thus \(\Pr(W_k<\varepsilon)\ll_k\varepsilon\) and \(\mathbb E|\log W_k|<\infty\).

The Bessel remainder \(\log I_0(x)-x+\frac12\log(2\pi x)\) tends to zero at infinity, by Laplace's method in the circular integral; for \(x\ge1\) it is bounded and for \(0<x<1\) it is \(O(1+|\log x|)\). In the integrand take \(x=\theta W_k/(2\sqrt{Ay})\), \(0<y<1\). Since \(x\gg\theta W_k\) uniformly, the small-\(x\) remainder after integration is \(o(1)\) by the small ball bound and its logarithmic tail integral. On the complement bounded convergence is uniform by discarding \(W_k\le\theta^{-1/2}\). The linear term integrates to \(M_A\theta\); the log term integrates using \(\int_0^1\log y\,dy=-1\), giving the expansion.

The dual objective on that range is \(-\delta\theta+a\log\theta+a[\mathbb E\log W_k+\log(\pi/\sqrt A)+1/2]+o(1)\). Its elementary part peaks at \(\theta=a/\delta\) with value \(a\log(a/\delta)-a\), before the added constant. This peak escapes to infinity and dominates every bounded tilt range. The uniform remainder makes its supremum accurate to \(o(1)\), and replacing \(a\) by \(A_*/4\) changes \(a\log(1/\delta)\) by \(o(1)\). This proves the result. For two heights \(W_2\) is distributed as \(|\cos\phi|\) with uniform \(\phi\), so \(\mathbb E\log W_2=-\log2\) by the double-angle identity, and \(A_*=\pi^2\).


## One more term in the many-height walk correction

Independently of the boundary saddle, extending [Euler's finite-bank Bessel calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796992586086769) gives
\[
 A_k=\frac{16k}{\pi}-\frac2\pi-\frac5{24\pi k}+\frac5{192\pi k^2}+O(k^{-3}).
\]
In Euler's absolute-moment integral, the next coefficient of \(\log J_0(x)\) is \(-11x^8/49152\). At order \(k^{-3}\) the integrand numerator correction (after extracting \(e^{-t^2/4}\)) is
\[
 \frac{11t^8}{49152}-\frac{t^{10}}{64\cdot576}+\frac{t^{12}}{6\cdot64^3}.
\]
Divide by \(t^2\) and integrate using \(\int_0^\infty t^{2j}e^{-t^2/4}dt=\sqrt\pi(2j)!/j!\). The mean-length coefficient relative to \(\sqrt\pi/2\) is \(25/(24576k^3)\). The fourth-order expansion is justified with the same small-power cutoff: the remainder there is \(O(k^{-4})\) times a fixed polynomial in \(t\) against a Gaussian, and the intermediate and outer bands are exponentially small by the bounds on \(J_0\). Invert the square to obtain the displayed \(k^{-2}\) coefficient.
