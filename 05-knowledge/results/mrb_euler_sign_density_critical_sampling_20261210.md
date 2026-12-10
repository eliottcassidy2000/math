# The MRB Euler signs: a critical sampling scale between density and oscillation

Fix a starting shift $b>0$ and take the sign of its Euler–Newton difference, or of the corresponding Euler remainder after choosing the consistent alternating-sum convention. The positive indices have **logarithmic density $1/2$** but ordinary lower and upper densities **$0$ and $1$**. The transition between these statements has an explicit scale and distribution. No arithmetic classification of the MRB constant follows.

For $T=\log X$ put $q_T=\sqrt{\log T/(2T)}$, and for $0\le\alpha_X\le1$ define
$$
 D_{\alpha_X}(X)=
 \frac{\sum_{1\le k\le X} k^{-1+\alpha_X}\,\mathbf1_{\{\text{sign at }k>0\}}}
 {\sum_{1\le k\le X} k^{-1+\alpha_X}}.
$$
Let $\phi_b(T)$ be the continuous saddle phase from the [MRB two-saddle sign law](https://github.com/eliottcassidy2000/math/blob/35efa0b7caa44f66c042ebafa67d1d9a9c221f41/05-knowledge/results/mrb_euler_complex_saddle_sign_changes_20261210.md). For a sign convention inserting an overall minus sign, translate this phase by $\pi$. The conclusions are:

* If $\alpha_X/q_T\to0$, then $D_{\alpha_X}(X)\to1/2$, including $\alpha_X=0$.
* If $\alpha_X/q_T\to r\in(0,\infty)$, then
  $$
  D_{\alpha_X}(X)-H_r(\phi_b(T))\to0,\qquad
  H_r(\theta)=\int_0^\infty r e^{-rv}\mathbf1_{\{\cos(\theta-v)>0\}}\,dv.
  $$
  The set of limit points is the full interval $[a_r,1-a_r]$, where $a_r=(1+e^{\pi r})^{-1}$.
* If $\alpha_X/q_T\to\infty$, the weighted density approaches the current sign indicator along every sequence staying a fixed phase distance from a crossing. In particular its lower and upper limits are 0 and 1. This includes ordinary density, $\alpha_X=1$.

In the middle regime there is a further distributional statement: when the endpoint $X$ is itself sampled with logarithm uniform on a growing interval, the weighted density converges in law to the density
$$
       \frac{\mathbf1_{[a_r,\,1-a_r]}(x)}{2\pi r}
                   \left(\frac1x+\frac1{1-x}\right)\,dx.
$$
Thus the critical statistic is not itself uniformly distributed on its interval of limit points.

## 1. From signs on integers to an alternating clock

The saddle proof gives a real interpolation whose sign agrees with $\cos\phi_b(t)$ apart from phase errors $o(1)$ near zeros. There is exactly one simple crossing $t_j$ in each sufficiently late cosine window, and the phase error of that crossing tends to zero. Also $\phi_b'(t)\sim q_t$ and $\phi_b(t)\sim\sqrt{2t\log t}$. Consequently the number of crossings through log order $T$ is
$$
 N_b(T)\sim\frac{\sqrt{2T\log T}}{\pi},\qquad
 t_{j+1}-t_j\sim\pi/q_{t_j}.
$$
To justify the spacing, the phase increments are $\pi+o(1)$ and the regular variation of the phase shows $t_{j+1}/t_j\to1$; now use the derivative asymptotic uniformly between the two endpoints. Hence spacings tend to infinity, but adjacent spacings have ratio tending to one. The same facts hold for the Euler remainder by its real interpolation in the cited proof.

Let $I_b(t)$ be the interpolation's positive sign indicator. For $\alpha\in[0,1]$, replace the weighted sums by $\int_0^T e^{\alpha t}I_b(t)\,dt$ and $\int_0^T e^{\alpha t}\,dt$. In the original $x$ variable the weight $x^{-1+\alpha}$ is decreasing, so the integral comparison term on cells without crossings telescopes to $O(1)$. Cells around crossings or exact integer zeros contribute at most $O(N_b(T)+1)$; each cell has weight at most one. The denominator is at least $T$ and $N_b(T)=o(T)$, so this replacement has normalized error $o(1)$ uniformly in the indicated range. It is immaterial how zeros are assigned.

## 2. The critical profile and both endpoints

If $\alpha_X/q_T\to r\in(0,\infty)$, then $\alpha_XT\to\infty$. Under the weighted integral the variable $v=q_T(T-t)$ converges to an exponential of rate $r$. For bounded $v$ one has uniformly
$$
 \phi_b(T-v/q_T)=\phi_b(T)-v+o(1).
$$
This follows by integrating $\phi_b'(t)\sim q_t$ over an interval of relative length $o(1)$. The total measure of the small crossing-phase exceptions tends to zero on each bounded $v$ interval, uniformly in the endpoint phase, and the remaining exponential tail is uniformly small. This proves the critical formula.

If $\alpha_X/q_T\to\infty$, the same weighted backward phase concentrates at zero. At phases a fixed distance from any crossing this yields the claimed pure sign. Alternating midpoints exist arbitrarily late and can be reached on the integer $X$ mesh, whose increments in log time tend to zero.

For $\alpha_X/q_T\to0$, work first on $[\delta T,T]$ for fixed $\delta>0$. Pair adjacent full positive and negative sign intervals. Their lengths have ratio $1+o(1)$ uniformly there. On each pair the relative variation of the weight is $o(1)$ because its log variation is $O(\alpha_X/q_T)$. Thus their positive weighted mass is $(1/2+o(1))$ times the paired mass. Each incomplete pair at an endpoint has normalized mass $O((\alpha_X+1/T)/q_T)=o(1)$: the maximal normalized weight is $\alpha_X/(1-e^{-\alpha_X T})\le\alpha_X+1/T$, interpreted as $1/T$ at zero. The part $[0,\delta T]$ has at most $\delta$ of the normalized mass by monotonicity. Let $\delta\to0$.

For the explicit profile, its derivative within a half-period is $H_r'=r(\mathbf1_{\{\cos>0\}}-H_r)$. On the positive half-period it runs from $a_r$ to $1-a_r$ as $1-(1-a_r)e^{-rv}$, with $0\le v\le\pi$ the phase since its left end; on the negative half it runs back as $(1-a_r)e^{-rv}$. This proves the range. The phase modulo $2\pi$ is asymptotically uniform in log-time measure: on each sufficiently late full phase turn the reciprocal speed $1/\phi_b'(t)$ varies by a relative $o(1)$, and the last partial turn has length $O(1/q_T)=o(T)$. Pushing uniform phase through the two branches gives the displayed density since their Jacobians are respectively $1/[r(1-x)]$ and $1/(rx)$.

## 3. Reading the start shift from rare disagreements

The [matched start-shift transport](https://github.com/eliottcassidy2000/math/commit/26371ca8794032fd0d9097f3bdbb6fa3a9073f89) says that for two fixed starting shifts $b,c$, corresponding crossings in log order differ by
$$
       \Delta+o(1),\qquad \Delta=\psi(c)-\psi(b).
$$
The refined trigamma term tends to zero and does not change the constant here. Aligned intervals have the same sign away from the matching boundaries, as the two normalized saddle phases differ by $o(1)$ at the same log order (the only change is the gamma amplitude). Their disagreement is therefore confined to one window of length $|\Delta|+o(1)$ per crossing, with only negligible endpoint and integer-cell errors. In particular, writing $\mathcal D_{b,c}$ for the disagreeing indices under the same global sign convention, one gets for $b\ne c$
$$
 \sum_{\substack{k\le X\\ k\in\mathcal D_{b,c}}}\frac1k
 \ \sim\
 \frac{|\psi(c)-\psi(b)|}{\pi}\sqrt{2\log X\,\log\log X},
 \qquad
 \liminf_{X\to\infty}\frac{\#(\mathcal D_{b,c}\cap[1,X])}{X}=0,\quad
 \limsup_{X\to\infty}\frac{\#(\mathcal D_{b,c}\cap[1,X])}{X}
 =1-e^{-|\Delta|}.
$$
For the latter claim the cumulative count just before the latest disagreement window is negligible relative to its left endpoint, because the preceding window ends a diverging distance back in log time. Inside the window the new fraction is a monotone rise, ending at $1-e^{-|\Delta|}+o(1)$; it decreases until the next window. At any earlier endpoint an exact integer zero can alter only $O(N_b(T)+1)$ terms, negligible here. For $b=1,c=2$, the gamma functional equation makes $\Delta=1$: disagreement has zero logarithmic density but ordinary upper density $1-e^{-1}$. The same comparison holds between two Euler remainders because averaging moves their physical crossings by a bounded index offset, hence changes their log crossings by $o(1)$.

The profinite excess discussion separated total mass from its localization; here the logarithmic average loses all of the fixed-width disagreement windows in density, while the ordinary upper density sees only the last one. The result is about the distribution of convergence signs, not the value or irrationality of the constant.
