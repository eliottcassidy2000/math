# The high totient count saddle has two Poisson edges and a shifted maximum

Use [the arithmetic count-resolved saddle](https://github.com/eliottcassidy2000/math/commit/75a0821a8d52e29b0d87e2b2978345f1e6763c03) with \((\log\log P)^4\le j\le(\log P)^{1-\epsilon}\), any fixed \(\epsilon>0\). At a count \(n\) in the central Gaussian window, let \(z\) be its exact deficit saddle, \(W_i=zD_i\) the scaled visible deficits, and define
\[
 b_n=\log n-\log\!\left(1-\frac{\log n}{z}\right).
\]
Conditional on exceeding \(j\) in this sector,
\[
 \sum_{i=1}^n\delta_{nW_i}\quad\text{and}\quad
 \sum_{i=1}^n\delta_{W_i-b_n}
\]
converge respectively to the rate-one Poisson process on \([0,\infty)\) and the Poisson process of intensity \(e^{-x}\,dx\) on \(\mathbb R\). They are independent of each other, of the scaled exponential slack, and of the observed-count Gaussian bulk readouts described below. The limits are uniform on bounded central count windows, so are also independent of the outer count Gaussian. In particular the farthest deficit is Gumbel after centering at \(b_n\), not in general at \(\log n\). If \(j=(\log P)^{a+o(1)}\), \(0<a<1\), the extra centering tends to \(\log(1+a)\).

## Start with the exact one-coordinate saddle

Before imposing the sum constraint, the scaled density is
\[
 g_z(w)=\frac{e^{-w}}{zZ(z)(1-w/z)}\,\mathbf1_{[0,z/2]}(w),
 \qquad Z(z)=\int_0^{1/2}\frac{e^{-zv}}{1-v}\,dv .
\]
Throughout the stated range, \(zZ(z)\to1\) and \(\log n/z\le1/2-\delta_\epsilon\) for some fixed positive \(\delta_\epsilon\), since \(z\sim\log(j\log P)\) in the central count window. For bounded \(u\ge0\), \(g_z(u/n)\to1\); for bounded \(x\in\mathbb R\), \(n g_z(b_n+x)\to e^{-x}\). The factor \(1/(1-w/z)\) matters at the far edge even though \(g_z\) tends to the exponential density for any fixed \(w\).

Take nonnegative smooth compactly supported edge tests \(\varphi_-,\varphi_+\) and a bounded smooth bulk test \(f\) of bounded variation. Let \(f_0=f-E_{g_z}f\). Insert the product of the one-coordinate factors
\[
 H_n(w)=\exp(t f_0(w)/\sqrt n-\varphi_-(nw)-\varphi_+(w-b_n)).
\]
Under \(g_z\), the two edge windows are disjoint and each has probability \(O(1/n)\). A Taylor expansion gives
\[
 (E_{g_z}H_n)^n\longrightarrow
 \exp\!\left(\tfrac12t^2\operatorname{Var}(f(E))-
 \int_0^\infty(1-e^{-\varphi_-})\,du-
 \int_{\mathbb R}(1-e^{-\varphi_+})e^{-x}\,dx\right),
\]
where \(E\sim\mathrm{Exp}(1)\). Cross terms of edge and bulk tests are \(o(1/n)\) at one coordinate. Under the normalized density \(g_z H_n/EH_n\), the mean shifts by \(t\operatorname{Cov}(f(E),E)/\sqrt n+o(n^{-1/2})\): changing the edge windows moves it by at most \(O((1+\log n)/n)\). Its variance still tends to 1.

## Conditioning preserves the edge factors

The density local CLT used in the count-sector proof is robust to these modifications. The modified one-coordinate densities converge in \(L^1\) to the unit exponential, have uniformly bounded third absolute moments, and uniformly bounded variation. For the shrinking near-zero cutoff, the derivative of \(\varphi_-(nw)\) contributes \(O(1)\) to the variation because its support has length \(O(1/n)\); the other factor has a translate of a fixed support. Thus the same Fourier proof applies: quadratic decay near zero, uniform contraction on compact annuli, and a \(C/|t|\) bound at infinity. At the old sum boundary, the new density has the extra constant \(\exp(-t^2\operatorname{Cov}(f(E),E)^2/2)\) from the shifted mean. It is unchanged uniformly across bounded amounts of scaled slack. Multiplying the soft slack weight by \(\exp(-a\,\mathrm{slack})\), \(a\ge0\), contributes \(1/(1+a)\) by the slack integral; larger slack is dominated using the uniform density bound. The joint transform therefore factors into those of the two Poisson processes, the exponential slack, and a centered Gaussian with variance \(\operatorname{Var}(f(E))-\operatorname{Cov}(f(E),E)^2\). Linear combinations give the analogous joint bulk covariance for finitely many tests. Smooth edge tests determine the two point processes.

To pass also to the largest far mark, note that prescribing one coordinate leaves a ratio uniformly bounded by a constant via the remaining-sum density bound. Thus a union bound gives an upper bound \(C n\int_{b_n+x}^{z/2}g_z(w)\,dw\le C' e^{-x}\) for \(x\ge0\), preventing escape beyond the compactly tested windows. The prime-grid replacement in the arithmetic count-sector proof moves these coordinates by \(o(1)\) even after multiplication by \(nz\), and the omitted low-jump faces have vanishing conditional probability. This transfers the joint laws to the actual prime marks. This is a statement about the rare conditioned tail, not about a finite positive derivative in Erdős #50.
