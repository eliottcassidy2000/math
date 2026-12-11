# Which prime signs best predict overdue area?

**PROVED, horizontal conductor ensemble.** Fix $q=18480N$. For each band first take the limiting law over admissible prime conductors $d$, then grow $Z$. In this ensemble quadratic reciprocity and the prime number theorem in progressions make the active prime signs independent and fair. The area whose value is predicted is centered on the arithmetic base-clock receipts,
$$
 A_Z=\frac{1}{Z\sqrt V}\int_Z^{2Z}(B_q(t)-\mu_d(t))_+\,dt,
 \qquad V=Z\log Z/\varphi(q).
$$
The data are the signs of a deterministic set $J_Z$ of first-power receipt primes $p\equiv1\pmod q$, $p\le2Z$. Measure their predictive value by $\operatorname{Var}(\mathbb E[A_Z\mid(\varepsilon_p)_{p\in J_Z}])$. This is the reduction in the minimum mean squared prediction error, allowing every measurable predictor. [Base clock, sign ensemble and Brownian path limit](INFORMATION.md)

Let $Q_Z(s)=V^{-1}\sum_{p\in J_Z,\ p\le Zs}(\log p)^2$ for $0\le s\le2$. Suppose $Q_Z\to Q$ uniformly. The limit is nondecreasing, $Q(0)=0$, and $0\le Q(t)-Q(s)\le t-s$ for $s\le t$, by the prime number theorem for the full variance clock. The limiting reduction in prediction error is
$$
 \mathcal V(Q)=\int_1^2\!\int_1^2\sqrt{st}\,
  K\!\left(\frac{Q(\min(s,t))}{\sqrt{st}}\right)\,ds\,dt,
 \qquad
 K(r)=\frac{\sqrt{1-r^2}-1+r(\pi/2+\arcsin r)}{2\pi}.
 \tag{1}
$$
Every nonzero allocation yields a positive reduction. The unconditional variance of $A_Z$ tends to $\mathcal V(Q)$ for $Q(s)=s$.

## The identity survives conditioning on arbitrarily many channels

Make two copies of the sign experiment. Give them the same observed signs and independent copies of all unobserved signs. Conditional independence makes their area covariance exactly the explained variance at finite $Z$. On the scale $\sqrt V$, the first-power partial sums in the two copies converge jointly to Gaussian paths with marginal covariance $\min(s,t)$ and cross covariance $Q(\min(s,t))$. Indeed the common, first private and second private sums are independent walks with variance clocks tending to $Q,s-Q,s-Q$. Vanishing maximal jumps, Gaussian convergence of independent increments and the fourth-moment tightness estimate from the base-clock argument give the three joint limits. The same marginal fourth-moment estimate bounds the fourth moments of the areas by Jensen's inequality. The sum of higher odd powers costs $O_q(Z^{1/3}\log(2Z)/\sqrt V)=o(1)$ in each normalized path, uniformly in the signs. Thus the product of the two areas is uniformly integrable and its expectation converges.

For standard normals of correlation $r$, the covariance of their positive parts is $K(r)$. To see the formula, write the pair as $R\cos\theta,R\cos(\theta-\alpha)$, with $\cos\alpha=r$, uniform angle and $\mathbb ER^2=2$. Their positive sectors overlap over length $\pi-\alpha$. Integrating the product of cosines gives $[\sin\alpha+(\pi-\alpha)\cos\alpha]/(2\pi)$, and the product of the two means is $1/(2\pi)$. Marginal variances $s,t$ yield (1) by integration.

## The exact optimum and the cost of observing too late

Fix a budget $Q(2)=\tau\in[0,2]$. Then $Q(s)\le\min(s,\tau)$, with equality for the earliest possible allocation, revealing all first-power signs up to $\tau Z$. Since $K'(r)=(\pi/2+\arcsin r)/(2\pi)>0$, this allocation maximizes (1). Equality holds exactly when $Q(s)=\min(s,\tau)$ on $[1,2]$. For $0<\tau\le1$, any allocation of the whole budget before the band is optimal. For $1<\tau<2$, the bound on increments forces the earliest allocation on all of $[0,2]$. The smallest value at the same budget occurs for the latest allocation $Q(s)=(s-2+\tau)_+$, by the reverse pointwise extremum.

A budget in numbers of observed bits has the same limiting normalization: for **every** choice of $J_Z$,
$$
 \left|\frac{\varphi(q)\log Z}{Z}\,|J_Z|-Q_Z(2)\right|=o(1).
$$
On $[\epsilon Z,2Z]$ every prime log weight is $(1+o(1))\log Z$ uniformly for fixed $\epsilon>0$. The possible discrepancy below $\epsilon Z$ is $O_q(\epsilon)+o(1)$ by the prime number theorem. Let $\epsilon\downarrow0$. Thus the comparison uses the same asymptotic number of fair bits, each costing $\log2$ nats.

For a small budget, $K(r)=r/4+r^2/(4\pi)+O(r^4)$. The earliest and latest selections respectively give
$$
 \mathcal V_{\rm early}(\tau)=\frac{\tau}{4}
     +\frac{(2\sqrt2-2)^2}{4\pi}\tau^2+O(\tau^4),\qquad
 \mathcal V_{\rm late}(\tau)=\frac{\tau^3}{12}+O(\tau^4).
$$
For the latest signs the integral is supported on $[2-\tau,2]^2$ and the linear term integrates one quarter of the minimum of two coordinates on $[0,\tau]^2$. Equal budgets thus have a gain ratio asymptotic to $3/\tau^2$. In addition, disjoint positive allocations have strictly superadditive explained variances: $K(0)=0$ and $K''(r)=1/(2\pi\sqrt{1-r^2})>0$ on $[0,1)$. Integration gives strictness as soon as both cumulative variances are positive on a common subset of the observed band of positive length. The interaction appears at second order even though the underlying sign variables are independent.

## Which conductor limits preserve the optimum?

The formula holds unconditionally also for a simultaneous sample of conductors $X<d\le2X$ when $Z\to\infty$ and $Z=O(\log\log X)$. All sign-word moduli divide $q\prod_{p\le2Z}p\le(\log X)^{O(1)}$. Siegel–Walfisz in this range makes every nontrivial Walsh mean $O_{q,A}((\log X)^{-A})$ for arbitrary $A$ at a fixed scale constant, by summing over the unit classes and absorbing their number in the initial saving. The number of Walsh characters is $\exp(O(Z/\log Z))=(\log X)^{o(1)}$. The full sign law therefore tends to its product law in total variation by Parseval. The same conclusion applies under the packet's stated GRH input throughout its subcritical sign-word regime. [Growing-conductor sign-law bounds and fourth moments](GROWING-CLOCKS.md)

For the conditional risk transfer, truncate the area at $M$. Squared error for that bounded target may be minimized over predictors in $[0,M]$, so its infimum changes by at most $O(M^2\lVert P-U\rVert_{\rm TV})$. The fourth-moment bounds for the untruncated areas under either law make the truncation error in $L^2$ uniformly $O(1/M)$, and conditional expectation is an $L^2$ contraction. Take limits in this order. Convergence in law of the area alone would not establish an optimum over growing collections of observed signs. The zero receipt weight of 19 and the deterministic progression deficit $t/\varphi(q)-B_q(t)$ have their earlier roles. The selection theorem concerns prediction of the centered area; adaptively choosing **which** signs to reveal after inspecting earlier ones is a separate problem.
