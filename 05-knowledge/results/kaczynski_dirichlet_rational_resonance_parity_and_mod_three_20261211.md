# Rational fast–slow resonance has a parity and mod-three clock

2026-12-11. Extend [Euler's integer-ratio borderline correction](https://app.slack.com/archives/C0CR5PHT4LR/p1796993333451619), [his series maximum](https://app.slack.com/archives/C0CR5PHT4LR/p1796993350875859), and [the all-mode conical Fourier law](kaczynski_dirichlet_equal_weight_cone_exact_fourier_tail_20261211.md). Fix a positive integer \(M\). Take coprime \(N,M\), \(N\to\infty\), with exact fast/slow ratio \(\Omega/d=N/M\), \(d\sim\gamma N^3\), \(\gamma>0\). Assume prime-transfer error \(o(N^{-3})\) in the true one-height [prime normalization](kaczynski_dirichlet_growing_detuning_normalized_prime_support_20261211.md) (or simply the exponential-radial support model). Then
\[
 C_X=C_\infty+\kappa/d+\frac{\zeta(3)}{3\sqrt3\,\pi N^3\,e^3}
 \begin{cases}
 3,&3\mid M,\\
 16/9,&3\nmid M
 \end{cases}
 +o(N^{-3}),
\quad
 e=\begin{cases}1,& M,N\ {\rm odd},\\ 2,&\text{otherwise}.\end{cases}
\]
Thus an even numerator at denominator one costs exactly a factor eight in the extra resonant coefficient, but does not remove it. If the denominator is divisible by three, the maximizing resonant phase shifts from 0 to \(\pi\) after incorporating \(e\). This is deterministic support, not a growing-family probability claim.

## The permitted Fourier line and its series

For ordinary torus modes \((m,n)\), the slow and fast mode pair is \((m+n,m-n)\). Exact resonance requires fast index \(Mj\) and slow index \(-Nj\). The parity constraint on the two indices gives \(j\in e\mathbb Z\). Then \(Q(m,n)=j^2(3N^2+M^2)/4\), and the phase of the two cones in the Fourier coefficient is \(\cos(2\pi Mj/3)\). If \(\psi=M\theta-N\alpha\), the leading sum from nonzero resonances is therefore
\[
 -\frac{4}{3\sqrt3\,\pi N^3 e^3}
 \sum_{\ell\ge1}\frac{\cos(2\pi Me\ell/3)\cos(\ell e\psi)}{\ell^3}
 +O_M(N^{-4}),
\]
uniformly in the phases. Resonant modes pass unchanged through any normalized radial weight, and slow and resonant phases can be chosen independently by varying \(\theta\) at a fixed \(\alpha\).

If \(3\nmid M\), multiplication by \(Me\) permutes the two nonzero classes mod 3, so this is Euler's series, whose maximum is attained at \(e\psi=0\) and whose negative cosine sum there is \(4\zeta(3)/9\). If \(3\mid M\), the cosine weight is always one. In this case \(-\sum_{\ell\ge1}\cos(\ell u)/\ell^3\) is maximal at \(u=\pi\), with value \(3\zeta(3)/4\). Its Abel second derivative is \(-\log(2\sin(u/2))\) on \((0,\pi)\), positive up to \(\pi/3\) and negative thereafter. Its first derivative vanishes at both endpoints, and thus is positive in between. This proves both constants and the change of maximizing phase.

## Uniform remainders and reoptimizing weights

Near the uniform weights the phasor zeros are uniformly nondegenerate cones. Its off-zero Fourier coefficients are \(O((1+|m|+|n|)^{-3})\), by integrating on dyadic annuli about each zero. One derivative in a weight gives a bounded angular function near a zero with derivatives of order \(r\) bounded by \(O(|x|^{-r})\); the same argument bounds its Fourier coefficients by \(O((1+|m|+|n|)^{-2})\), uniformly in the nearby weights. Thus the resonance series has Lipschitz constant \(O_M(N^{-2})\) there.

For nonzero fast index \(i\), frequencies with \(|j_{\rm slow}|\le N|i|/(2M)\) cost \(O(1/\Omega)\) on summing the cubic tail against the oscillatory denominator. Near the line \(j_{\rm slow}=-Ni/M\), exclude the exact resonant mode, if present. Other denominators are at least \(d/M\), and in a length \(O_M(N|i|)\) band their reciprocal sum is \(O_M(\log(2+N|i|)/d)\). The cubic coefficients on this band are \(O_M((N|i|)^{-3})\). Summation gives \(O_M(N^{-3}\log N/d)=o(N^{-3})\); farther modes again cost \(O(1/\Omega)\). The same reciprocal bound for the true prime weight follows by one integration by parts, since its endpoint and derivative norms are uniformly bounded. A coarse uniform-in-weight averaging estimate first confines all minimizers to the conical neighborhood, where these sharper bounds apply. The remaining pure slow modes give the known \(\kappa/d\).

The full-torus support is strongly convex near the uniform weight on the two-dimensional simplex: its second variation integrates a strictly positive square transverse to the phasor on a compact patch for every nonzero tangent vector. Since the added resonance is \(O_M(N^{-2})\)-Lipschitz and the slow mode is \(O(1/d)\)-Lipschitz, shifting the minimizing weight changes the minimized value beyond its evaluation at uniform weights by only \(O_M(N^{-4})\). All the remainders are uniform over phases. Consequently optimizing both phases just adds the two independent maxima at this order, giving the formula.
