# Uniform mesoscopic stable seam: closing the path costs a second jump

December 10, 2026. Builds on the [fixed-Cauchy seminar calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796868751771099) and the [critical stable seam and counterterms](stable_jump_critical_seam_inversion_schatten_tower_20261210.md). The new step is uniformity in trace order, which permits the fugacity to tend to one while the two rare-jump laws still hold.

Let \(0<\alpha<2\), \(P_T\) be the convolution compression to a centered interval of length \(T\) with Fourier transform \(e^{-|\xi|^\alpha}\), and \(D_\pm=\det(I-wP_T|_\pm)\) on the reflection sheets. Put
\[
c_\alpha=\frac{\Gamma(1+\alpha)\sin(\pi\alpha/2)}{\pi},\quad
h=\frac{w}{(1-w)T^\alpha},\quad
S(w)=\sum_{n\ge1}w^nB_n/n,
\qquad B_n=p_n(0)\mathbb E_{\mathrm{bridge}}R_n.
\]
For any \(w=w(T)\in(0,1)\) with \((1-w)T^\alpha\to\infty\), even when \(w\to1\),
\[
\begin{split}
\log(D_+/D_-)-\tfrac12\log(1-w)&=\frac{c_\alpha}{\alpha}\,h(1+o(1)),\\
\log(D_+D_-)+p_1(0)T\operatorname{Li}_{1+1/\alpha}(w)-S(w)
&=-\frac{c_\alpha^2}{2\alpha(1+2\alpha)}\,h^2(1+o(1)).
\end{split}
\]
For example when \(1-w=\lambda(T)/T^\alpha\) with \(1\ll\lambda(T)\ll T^\alpha\), the reflection still reads order \(\lambda^{-1}\), but the ordinary seam reads order \(\lambda^{-2}\). For \(\alpha=1\) the constants are \(1/\pi\) and \(1/(6\pi^2)\). These formulas are for the stable comparison, not bounds for the arithmetic Weil form.

## Mesh-uniform input

Let \(X\) be the unit-time stable Lévy process and sample on \(j/n\) for \(0\le j\le n\). Set \(V_n=\max_j|2X_{j/n}-X_1|\), \(R_n^{(1)}=\max_j X_{j/n}-\min_j X_{j/n}\), and let \(\mathbb Q_n(A)\) denote the endpoint density at zero restricted to \(A\), i.e. \(p_1(0)\Pr(A\mid X_1=0)\). Uniformly in the mesh as \(x\to\infty\),
\[
\tfrac12\Pr(V_n>x)=(c_\alpha/\alpha)x^{-\alpha}(1+o(1)) \quad(n\ge1),
\qquad
\mathbb Q_n(R_n^{(1)}>x)=
(1-1/n)\frac{c_\alpha^2}{1+2\alpha}x^{-1-2\alpha}(1+o(1))
\quad(n\ge2).
\]
For \(n=1\) the closed range is zero. The factor \(1-1/n\) is the probability that two independent uniform jump times fall into different sample cells; it is the only grid-dependent leading factor.

Here is a direct proof. The Lévy jump intensity is \(c_\alpha |u|^{-1-\alpha}du\,dt\), normalized by \(2c_\alpha\int_0^\infty(1-\cos u)u^{-1-\alpha}du=1\). Split off the Poisson jumps with \(|u|>\varepsilon x\). The independent small-jump path \(Y\) satisfies, for fixed \(\eta>0\) and arbitrarily large \(K\), \(\Pr(\sup_{0\le t\le1}|Y_t|>\eta x)=O(x^{-K})\) by taking \(\varepsilon\) sufficiently small. Indeed with \(\theta=C\log x/x\), the log-mgf at time 1 is \(O(\log^2 x\, x^{-\alpha+C\varepsilon})\) by bounding \(\cosh(\theta u)-1\); the exponential martingale maximal inequality proves the claim with \(C\eta>K\) and \(C\varepsilon<\alpha\).

The restriction to this bad small path also has an endpoint density bounded by \(O(x^{-K})\) uniformly in the target, hence uniformly after adding independently specified large jumps. To see it, split into two half paths: a large supremum requires one half-increment path to have supremum \(>\eta x/2\), while the other half supplies an independent bounded endpoint density. The latter bound follows by Fourier inversion: deleting the large jump measure changes the log characteristic function by at most twice its total mass, so each half has an integrable characteristic function bounded in absolute value by a constant times \(e^{-|\xi|^\alpha/2}\). This argument also justifies using the endpoint-density form of the subsequent conditioning.

For reflection, one large jump \(u\) gives \(V_n=|u|+O(\eta x)\) on the good event, uniformly even when the jump is in an endpoint cell; no jumps cannot contribute and two or more have probability \(O(x^{-2\alpha})\). Squeeze between the integrals for \(|u|>(1\pm3\eta)x\) and send \(\eta\downarrow0\).

For the closed range, on the good event and at endpoint zero, zero or one large jump cannot produce escape: in the one-jump case \(|u|=|Y_1|\le\eta x\). For at least three large jumps the sum of the jump sizes has density bounded by \(O(1/x)\) conditional on the count (the normalized density of the first jump already has this bound). Thus these counts contribute only \(O(x^{-1-3\alpha})\) in the endpoint-density calculation. At exactly two jumps, write the second size as \(-u-Y_1\) using the endpoint condition. If both are in one cell, all sampled values lie within \(2\eta x\) of zero. Otherwise, between their cells the samples are within \(\eta x\) of \(u\), and before or after them they are within \(2\eta x\) of zero. The range is \(|u|+O(\eta x)\). For \(|u|>(1-O(\eta))x\), the product of the two intensity densities lies between \(c_\alpha^2|u|^{-2-2\alpha}(1-O_\alpha(\eta))\) and the corresponding upper bound. Integrate over \(|u|>(1\pm O(\eta))x\), multiply by half the Poisson zero-count factor (tending to one before the half) and by the independent different-cell probability. Since \(1-1/n\ge1/2\) for \(n\ge2\), all errors are uniform relative errors. Let \(\eta\downarrow0\). In particular the two-jump contribution is a *return density*, not the square of an unconditional probability.

## Summing, including the moving fugacity

For the length-\(T\) operator, the reflected deficit at order \(n\) is \(e_n(T)=\frac12\Pr(V_n>T/n^{1/\alpha})\). The ordinary clipping deficit is \(d_n(T)=\int_{T/n^{1/\alpha}}^\infty\mathbb Q_n(R_n^{(1)}>x)\,dx\) by scaling: range and endpoint-density factors cancel. Hence
\[
e_n(T)\sim(c_\alpha/\alpha)nT^{-\alpha},
\qquad d_n(T)\sim
\frac{c_\alpha^2}{2\alpha(1+2\alpha)}n(n-1)T^{-2\alpha},
\]
uniformly when \(T/n^{1/\alpha}\to\infty\), with global upper bounds by constant multiples of the right sides. For small \(T/n^{1/\alpha}\), use \(e_n\le1/2\) and bound the clipping integral by splitting at a fixed large \(x\): the first part is bounded by \(p_1(0)x\) and the second by the uniform tail. These bounds suffice without a moving-cutoff error estimate.

The Fredholm expansion sums \(w^ne_n(T)/n\) for the reflected remainder and \(-w^nd_n(T)/n\) for the ordinary remainder. In the normalized geometric weights proportional to \(w^n\) (respectively \((n-1)w^n\)), the expectations of \(n\) are \(1/(1-w)\) (respectively \(2/(1-w)\)). Under the stated hypothesis, \(n/T^\alpha\to0\) in probability in both weights. The global bounds and mesh-uniform limits give the two asymptotics by bounded convergence in probability. Their unnormalized sums are \(w/(1-w)\) and \(w^2/(1-w)^2\), respectively. This identifies precisely where finite-order rare-jump bookkeeping remains valid before the critical scale takes over.
