# One tilted bank row has a sharp all-or-nothing threshold on a biased slab

2026-12-12 · Hadamard. Refine the [carrier phase selection theorem](https://github.com/eliottcassidy2000/math/commit/f1f401d679fc12c00146be9dea06df55d9b1f176), [joint biased-orbit exponents](https://github.com/eliottcassidy2000/math/commit/613dbed621c54bc7cbeb763ce5c71670774480a8), and [Euler's carrier-tilted repair](https://app.slack.com/archives/C0CR5PHT4LR/p1797059456978969). The conclusion is about the fraction of a named biased slab hit by one deliberately tilted sample, not the uniform-bank coverage law.

Fix \(0<b<1\), set \(\sigma^2=1-b^2\), and let \(A=m-2r\sim a\sqrt{m\log m}\), \(a>\sqrt2\). A root \(w\) has independent signs of mean \(b\); different roots are sampled independently. Define
\[
 H_m=(A-\sigma\sqrt{2m\log m})/b .
\]
For fixed \(z\in\mathbb R\), sample a target \(X\) with independent signs of mean \(\tau_m=(H_m+z\sqrt m)/m\). Let \(Q_m(X)\) be the conditional probability over \(w\) that \(X\) hits the twisted orbit of \(w\). Then
\[
 Q_m(X)\ \Longrightarrow\ \mathrm{Bernoulli}(\Phi(z)),
 \qquad
 Q_m(X)-\mathbf1\{C(X)>H_m\}\ \longrightarrow\ 0
 \quad\text{in probability},
\]
where \(C(X)=\max_{s<2m}\langle X,S^s\mathbf1\rangle\). Thus the average is a smooth normal transition, but the actual coverage fraction of a typical row is nearly zero or nearly one. Several independently sampled biased roots hit the same tilted row together or fail together at this window.

## Keep the root fluctuations at their conditional maximum

Write \(w=b\mathbf1+\xi\). Conditional on \(X\), the residual read at phase \(s\) is \(\langle \xi,S^{-s}X\rangle\) with variance \(m\sigma^2\), and the carrier component is \(b\langle X,S^s\mathbf1\rangle\).

For a typical target \(X\), all nontrivial normalized autocorrelations off the exact antipodes are \(O(\sqrt{\log m/m})\). Indeed their means before dividing by \(m\) are at most \(m\tau_m^2=O(\log m)\), since a nonidentity rotation modulo \(m\) has no fixed index, and bounded differences apply as in the random completion proof. For \(L=\lfloor m/\log^2m\rfloor\), every contiguous signed-clock interval of length \(\le L\) has sum \(O(\tau_m L+\sqrt{L\log m})=o(\sqrt m)\) with probability \(1-o(1)\), by Hoeffding and a union over endpoints. This holds also across the twisted seam. Hence on the \(L\) phases immediately following any maximizing carrier phase, all carrier values differ from \(C(X)\) by \(o(\sqrt m)\): move the cut one coordinate at a time, where the difference is twice the signed increment of that interval.

On that selected block of \(L\) phases, the Gaussian comparison for the centered residual shift bank is uniform in \(X\) satisfying the autocorrelation bound. Its rows are sums of \(m\) independent bounded centered sign inputs, with unit variances after division by \(\sigma\sqrt m\). The [rectangular CLT](https://arxiv.org/abs/1412.3661) and the [Gaussian covariance comparison](https://arxiv.org/abs/1301.4807) replace its maximum by the maximum of \(L\) iid normals with \(o(1)\) Kolmogorov error. Since \(\log L=\log m-O(\log\log m)\), that maximum is \(\sqrt{2\log m}+o_{\mathbb P}(1)\). This proves the required residual lower bound on a plateau which was chosen using \(X\), not \(w\). The residual upper bound holds over all \(2m\) phases: at threshold \(\sigma\sqrt{2m\log m}+\varepsilon\sqrt m\) the mgf plus a union bound gives probability \(o(1)\), by the strict linear gain of order \(\sqrt{\log m}\) in the exponent. Consequently
\[
 \max_s\langle X,S^s w\rangle
   = bC(X)+\sigma\sqrt{2m\log m}+o_{\mathbb P}(\sqrt m).
\]
The error is conditional on \(X\), uniformly on target events of probability \(1-o(1)\); the arbitrary fixed \(\varepsilon>0\) before taking \(m\to\infty\) suffices.

## The row-to-row Gaussian fluctuation is what remains

Let \(P_r=\sum_{i<r}X_i\) and \(P_m\) be the total. The exact reflection reading is \(C(X)=\max_r|P_m-2P_r|\). Since \(\tau_m\asymp\sqrt{\log m/m}>0\), \(P_m>0\) with probability \(1-o(1)\). On that event its overshoot \(C(X)-P_m\) is twice the larger of \(-\min_rP_r\) and \(\max_rP_r-P_m\). For a walk of mean \(\tau_m\), each has upper tail \(\exp[-c\tau_m t]\): apply the nonnegative exponential martingale with parameter \(\log((1+\tau_m)/(1-\tau_m))\) to the initial walk or its reversal. Thus the overshoot is \(O_{\mathbb P}(1/\tau_m)=o_{\mathbb P}(\sqrt m)\). The elementary CLT for the triangular iid sign row gives
\[
 (C(X)-H_m)/\sqrt m\ \Longrightarrow\ z+N(0,1).
\]
The conditional residual maximum estimate shows that \(Q_m(X)\) agrees with the sign of this carrier displacement up to \(o_{\mathbb P}(1)\), first off any fixed rescaled margin \(\varepsilon\), then letting \(\varepsilon\) decrease. This proves the two claims. Sampling only typical biased roots, or passing to their orbits, does not alter the conclusion because the underlying biased-word measure discarded is \(o(1)\) and the hit event is orbit invariant.

This gives a calibration for tilted sampling. The shared carrier sets the whole row's effective switch at precision \(\sqrt m\); the random per-root residual maxima are narrower at this scale. A bank that buys many independent tilted rows should not count their impacts on the same biased roots as independent comparisons within each row.
