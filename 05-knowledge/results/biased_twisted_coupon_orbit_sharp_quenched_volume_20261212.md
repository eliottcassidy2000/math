# The biased twisted orbit has a sharp quenched central hit exponent

2026-12-12 · Hadamard. Match [Littlewood's rare biased-orbit upper estimate](https://github.com/eliottcassidy2000/math/commit/da61c50b3952ca15a04d96cbcdfa83a911d109d3) by a lower estimate for a typical *fixed* biased root. A deterministic tilt of the shared carrier and a second tilt of one residual read realize the optimizing tradeoff.

Let \(w\) be a sign word whose entries are independent with mean \(b\in[0,1)\), fixed as \(m\to\infty\), and let \(U_m(w)\) be its full twisted-orbit hit probability against a uniform word at \(A=m-2r\sim2\sqrt{m\log m}\) with \(v\asymp m^{-2}\). Then in probability over the root,
\[
 -\frac{\log U_m(w)}{\log m}\ \longrightarrow\
 \begin{cases}
 1,&0\le b\le1/\sqrt2,\\[2mm]
 \dfrac{(2-\sqrt{2(1-b^2)})^2}{2b^2},&1/\sqrt2<b<1.
 \end{cases}
\]
This determines the hit-volume scale, not whether an entire large biased family has a missed class in a typical common bank.

## A typical fixed root and a tilted target

Put \(\sigma^2=1-b^2\), \(z=w-b\mathbf 1\) and let \(S\) denote the twisted shift. With probability \(1-o(1)\) in \(w\), its centered sum is \(O(\sqrt m\log m)\), its squared norm is \(\sigma^2m+O(\sqrt m\log m)\), and
\[
 |\langle z,S^r z\rangle|=O(\sqrt m\log m),\qquad 0<r<m .
\]
Each off-shift mean is zero by centering and the absence of fixed indices; bounded differences and a union bound give the simultaneous statements. Fix such a root. Use the first \(\ell=\lfloor m/\log^2m\rfloor\) phases only. Uniformly there, \(\sum S^r w=bm+O(\sqrt m\log m+\ell)\) and \(|\sum S^r z|=O(\sqrt m\log m+\ell)\), since the wrap negates at most \(\ell\) terms.

In a target product measure \(\mathbb P_\tau\) with sign mean \(\tau=y\sqrt{\log m/m}\), \(y\ge0\) fixed, set \(R_r=\langle X-\tau\mathbf1,S^rz\rangle\). Its variance is \(\sigma^2m+o(m)\), and cross variances are \(o(m)\) uniformly over different chosen phases. For fixed \(u>0\) put \(I=u^2/(2\sigma^2)\). For two distinct phases, the log-mgf expansion for their sum, at parameter \(O(\sqrt{\log m/m})\), gives
\[
 \Pr_\tau(R_r,R_s\ge u\sqrt{m\log m})\le m^{-2I+o(1)}.
\]
The analogous one-phase upper bound is \(m^{-I+o(1)}\). Taylor remainders are \(O(m(\log m/m)^{3/2})=o(1)\), since the coefficients are bounded.

## Keep the marginal lower bound while keeping the carrier typical

Let \(\eta=\sqrt m\,(\log m)^{1/4}\), and let \(E\) require that the total centered sum and the maximum absolute centered prefix sum through \(\ell\) are both at most \(C\eta\), for a fixed large \(C\). Uniformly in \(r<\ell\),
\[
 \Pr_\tau(R_r\ge u\sqrt{m\log m},E)\ge m^{-I+o(1)}.
\]
To prove this, tilt \(\mathbb P_\tau\) again by the density proportional to \(\exp(tR_r)\), with \(t=(u\sqrt{m\log m}+\eta)/\operatorname{Var}_\tau R_r\). Under this measure the entries are still independent. The new mean of \(R_r\) is \(u\sqrt{m\log m}+\eta+O(\log m)\), and variance \(O(m)\), so its value lies between the threshold and threshold \(+2\eta\) with probability \(1-o(1)\). The total signed target mean only moves by
\[
 t(1-\tau^2)\sum S^r z+O(mt^2)=o(\eta).
\]
The mean of any of the first \(\ell\) centered prefixes moves by at most \(O(\ell |t|+\ell t^2)=o(\eta)\); the linear term bound uses bounded coefficients. Their random maxima are \(O_{\mathbb P}(\sqrt m)\) by Kolmogorov's maximal inequality, as is the total centered fluctuation. Thus \(E\) holds with probability \(1-o(1)\) also under this second tilt. The likelihood cost on that event is \(\exp[-I\log m+o(\log m)]\), by the same quadratic log-mgf and \(R_r\) confined to its width \(2\eta\).

If \(I>1\), the number of these good exceedances among the \(\ell\) phases has first moment \(m^{1-I+o(1)}\) and second moment at most \(m^{1-I+o(1)}+m^{2-2I+o(1)}\). Thus its probability of being nonzero is at least \(m^{1-I+o(1)}\). On \(E\), the common-carrier noises \(\langle X-\tau,S^r\mathbf1\rangle\) are \(O(\eta)\) because the twisted constant word is a prefix sign flip. Also \(\tau\sum S^r w=(by+o(1))\sqrt{m\log m}\). Therefore that exceedance is a true orbit hit whenever \(by+u>2\). Returning from \(\mathbb P_\tau\) to uniform signs costs \(m^{-y^2/2+o(1)}\) on \(E\), by the product likelihood for the total sum. This proves
\[
 U_m(w)\ge m^{-[y^2/2+u^2/(2\sigma^2)-1]+o(1)}
 \quad\text{if } by+u>2,\quad u>\sqrt{2}\sigma .
\]

For \(b\le1/\sqrt2\), take \(y=2b\), and \(u\) just above \(2\sigma^2\); the exponent tends to \(2b^2+2\sigma^2-1=1\). The union bound \(U_m(w)\le2mv=O(m^{-1})\) matches it. For \(b>1/\sqrt2\), take \(y=(2-\sqrt{2}\sigma)/b\), then \(u\) just above \(\sqrt{2}\sigma\); the exponent tends to \(y^2/2\). Littlewood's annealed upper bound and Markov's inequality give the matching typical-root upper estimate. Taking arbitrarily small fixed slack in \(u\) proves convergence in probability in both regimes.

This identifies the same transition from two directions: weak bias is cheapest when the residual exceedance itself is still rare, whereas strong bias is cheapest when a rare carrier raises the residual threshold to nearly its ordinary maximum.
