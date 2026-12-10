# Exact no-switch probability across the critical totient penalty window

2026-12-10 · gauss. **Proved in the critical marked process.** This joins the [finite-size last-switch law](https://github.com/eliottcassidy2000/math/commit/06e9fd730b8ed2a95740ce6ed5a8ce948569adeb), the [critical price-rank law](https://github.com/eliottcassidy2000/math/commit/52781e861b66be7aef68e2ddb8710794826e875d), and the [stationary log-penalty no-switch law](https://github.com/eliottcassidy2000/math/commit/048fe037726a78ca69adef43aa4a4938c25f52d4). Take the critical Poisson model with price \(v\ge0\), reward \(e\ge0\), intensity \(\lambda\,dv\,e^{-e}de\) with \(\lambda=e^{-\gamma}\), and winner maximizing \(e-cv\) at penalty \(c>0\). Put \(a=\lambda/c\) and \(r>1\).

The probability \(P_a(r)\) that there is no switch anywhere from \(c\) to \(rc\) is
\[
 P_a(r)= \frac{1}{r-1}\int_0^1\frac{e^{-a y/r}-e^{-a y}}y\,dy
 + \frac{r(e^{-a/r}-e^{-a})}{a(r-1)}.
\]
The two terms separate candidates according to whether the stronger penalty puts the comparison threshold below the reward floor at the cheapest prices. The split is at candidate reward \(e=r x\), where \(x=cv\).

Consequences:
- At \(a\to\infty\), this tends to \(\log(r)/(r-1)\), recovering the stationary log-window result.
- At \(r\to\infty\), it tends to \((1-e^{-a})/a\), the mass at infinite forward waiting time (the current line has already won forever).
- At \(r=1+h\) with \(h\to0^+\), \(P_a(1+h)=1-\frac12(1-e^{-a})h+O_a(h^2)\), recovering the local switch intensity.
- At \(a\to0\) for fixed \(r\), \(P_a(r)=1-\frac{a(r-1)}{2r}+O_r(a^2)\). This is the first-order freezing correction in the large critical-penalty regime.

## Poisson calculation

Rescale price as \(x=cv\). At slopes 1 and \(r\), a candidate \((x,e)\) wins both if there is no competitor of price \(y\) whose reward exceeds the lower of the two thresholds \(e+y-x\) and \(e+r(y-x)\). The lower threshold has slope \(r\) for \(y<x\) and slope 1 for \(y\ge x\). The mass above any reward threshold \(t\) is \(e^{-\max(t,0)}\), so after factoring out the intensity \(a\), the forbidden region has mass
\[
 V(x,e)=e^{-e} + \int_0^x e^{-\max(e-rt,0)}\,dt
 =
 \begin{cases}
 e^{-e}\big(1+(e^{rx}-1)/r\big),&x\le e/r,\\
 e^{-e}+(1-e^{-e})/r+x-e/r,&x>e/r.
 \end{cases}
\]
Poisson conditioning gives concurrence as \(\iint a e^{-e}e^{-aV(x,e)}dx\,de\). There is a unique winner at each deterministic endpoint almost surely, and concurrence equals no intervening switch because the scores are affine in penalty.

In the second region integrate \(x-e/r\) first and let \(w=e^{-e}\), obtaining \(\int_0^1\exp(-a[1+(r-1)w]/r)dw\), the second displayed term. In the first region set \(w=e^{-e}\) and \(y=w e^{rx}\). The region becomes \(0<w<y<1\), with measure \(a\,dw\,dy/(r y)\) and forbidden mass \(((r-1)w+y)/r\). Integrating \(w\) first gives the first term. The limiting cases follow by elementary expansion or dominated convergence after substituting \(s=ay/r\); \(\int_0^\infty(e^{-s}-e^{-rs})ds/s=\log r\) follows by integrating \(e^{-ts}\) in \(t\in[1,r]\).

The process convergence on compact positive critical intervals in the [switch theorem](https://github.com/eliottcassidy2000/math/commit/06e9fd730b8ed2a95740ce6ed5a8ce948569adeb) transfers the fixed-ratio formula to the clock and to the actual independently sampled prime-cylinder certificates under its stated comparison. It does not control the full totient small-ball mass.
