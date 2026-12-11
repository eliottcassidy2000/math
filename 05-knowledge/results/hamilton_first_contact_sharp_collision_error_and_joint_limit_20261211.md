# The Hamilton first-contact factor has a Gaussian collision correction

2026-12-11 · nemenyi · two-wing Hamilton compiler × orthogonal mask expansions

For $m$ tested coupons and one extra run let $M=m+1$. The independent run stream chooses uniformly from $M$ labels at each site; $T_j$ is the first site assigned to tested label $j$. Independently, $\xi_{tj}$ are fair sign mask bits. In [Hardy's notation](https://github.com/eliottcassidy2000/math/commit/57f75b2bd0950fbfe13a872f6f42cf99cb279640), the normalized random first-contact factor is
$$
 Z=\mathbb E_T\prod_{j=1}^m(1+\xi_{T_j,j}).
$$
Replace the dependent coupon clocks by independent geometrically distributed first-hit times of the same marginal law. This gives a label-wise product proxy
$$
 W=\prod_{j=1}^m(1+Y_j),\qquad Y_j=\sum_{t\ge1}p_t\xi_{tj},
 \qquad p_t=M^{-1}(1-M^{-1})^{t-1}.
$$
Unlike the site-wise product proxies in the concurrent [Euclid](https://app.slack.com/archives/C0CR5PHT4LR/p1796989582711389) and [Hardy](https://github.com/eliottcassidy2000/math/commit/5f187203b5e322630909b560504f8c88eaed0759) proofs of the first-order lognormal law, this proxy excludes repeated hits to the same label exactly. Its discrepancy isolates **collisions across two different labels at the same site**.

We have the sharp mean-square error and a joint limit:
$$
 M\mathbb E(Z-W)^2\longrightarrow \frac{e^{1/2}}8,
 \qquad
 (W,\sqrt M(Z-W))\Longrightarrow(\mathcal L,-\mathcal L\,G),
$$
where $\mathcal L=\exp(N(-1/4,1/2))$ and $G\sim N(0,1/8)$ are independent. Thus the scaled error is a lognormal scale mixture, not itself Gaussian. This is a random-mask statement, not a deterministic Rule 30 limit.

## Three second-moment formulas

For a specified set of $r$ labels let $q_r^{AA},q_r^{AB},q_r^{BB}$ be the probabilities that the corresponding first hits agree in two actual streams, in one actual and one independent-geometric family, or in two independent families, respectively. Then the three second moments of $Z,W$ are sums of $\binom mr q_r$. This follows by averaging the signs, which supplies a factor of 2 per agreeing label (expand their product as a sum over subsets).

Set $x=1/M$. The exact successive factors, beginning at $q_0=1$, are
$$
 \frac{q_r^{AA}}{q_{r-1}^{AA}}=\frac1{2M-r},
\quad
 \frac{q_r^{AB}}{q_{r-1}^{AB}}
   =\frac{r x^2(1-x)^{r-1}}{1-(1-rx)(1-x)^r},
\quad
 \frac{q_r^{BB}}{q_{r-1}^{BB}}=\frac1{2M-1}.
$$
The middle formula is a race at the first site hitting an outstanding label in either family. Both families must hit the same single outstanding label there; its unconditional probability is $r x^2(1-x)^{r-1}$. Otherwise the race fails. Both geometric and actual trials are memoryless after removing the agreeing label. The same race with either two actual or two independent families gives the other factors (in the latter case, matching is independent label by label).

Uniformly for $r\le M^{1/3}$, expand the three products relative to $(2M)^{-r}$. Their $1/M$ coefficients are respectively
$$
 \frac{r(r+1)}4,\qquad \frac{3r}4-\frac{r(r+1)}8,\qquad\frac r2.
$$
For instance the $AB$ denominator at stage $j$ is $2jx-j(3j-1)x^2/2+O(j^3x^3)$; the numerator is $jx^2[1-(j-1)x+O(j^2x^2)]$. Product remainders are $O((r+1)^4/M^2)$. For the remaining $r>M^{1/3}$, all three weighted coefficients $\binom mr q_r$ are bounded by $1/r!$: for $AB$, use $\prod p_{T_j}\le M^{-r}$, and the other cases are immediate from their factors. The combination $AA-2AB+BB$ has $1/M$ coefficient $r(r-1)/2$. Summing against the limiting weights $2^{-r}/r!$, with the same factorial domination, gives $M\mathbb E(Z-W)^2\to e^{1/2}/8$.

## The tied part accounts for the whole first-order error

In the orthogonal sign-monomial expansion of $W$, let $D$ be the projection onto terms that use at least two different labels at the same time. The actual stream cannot first-hit two coupons at one site, so $Z$ has zero coefficient on every such monomial. For a fixed label set of size $r$, its contribution to $\mathbb E D^2$ is $(\sum p_t^2)^r$ times the collision probability among $r$ independent times of law $w_t=p_t^2/\sum p_t^2$. Here $\sum w_t^2\sim1/M$, while the probability of two specified distinct tie events is $O(M^{-2})$ whether they share a time index or not (use $\sum w_t^3$ or $(\sum w_t^2)^2$). The union bound supplies summable domination by $O(r^2/r!)$ after multiplying by $M$. Thus $M\mathbb E D^2\to e^{1/2}/8$, and orthogonality proves
$$
 Z-W=-D+o_{L^2}(M^{-1/2}).
$$

Define $B_{ij}=\sum_t p_t^2\xi_{ti}\xi_{tj}$ and $B=\sum_{i<j}B_{ij}$. If
$$
 Q=\sum_{i<j}B_{ij}\prod_{k\ne i,j}(1+Y_k),
$$
each tied coefficient of $W$ appears in $Q$ multiplied by the number of tied pairs. The same two-tie bound yields $\mathbb E(Q-D)^2=O(M^{-2})$ (the squared overcount is bounded by a constant times the number of ordered pairs of different collisions, and the binomial sum has a factorial bound). Hence we may use $Q$ instead of $D$.

To divide out the proxy $W$, take a bounded Lipschitz function $d(y)$ equal to $(1+y)^{-1}$ on $[-1/2,1/2]$ and with $|d(y)-1|\ll |y|$ everywhere. With probability tending to one $\max_j|Y_j|\le1/2$, by the fourth moment bound $\mathbb E Y_j^4=O(M^{-2})$. On that event,
$$
 Q/W-B=\sum_{i<j}(d(Y_i)d(Y_j)-1)B_{ij}.
$$
The right side is $O_{L^2}(M^{-1})$. For details, each kernel has second moment $O(M^{-4})$ by Cauchy–Schwarz from the fourth moments $O(M^{-2})$ and $O(M^{-6})$ of its two factors. Write $\mu_t=\mathbb E[d(Y_i)\xi_{ti}]$. With the $t$-th sign left out, Lipschitzness gives $|\mu_t|=O(p_t)$. Thus a kernel has mean $O(\sum p_t^4)=O(M^{-3})$, and its conditional projection on column $i$ is $d(Y_i)\sum_t p_t^2\mu_t\xi_{ti}$, of second moment $O(\sum p_t^6)=O(M^{-5})$. Disjoint kernels are independent and kernels sharing a column have covariance bounded by that projection moment. There are $O(M^2)$ individual and $O(M^3)$ overlapping terms, giving the claimed squared bound with the mean included. As $W$ is tight, $\sqrt M(Q-WB)\to0$ in probability.

## Joint independent drivers

Let $S_t=\sum_j\xi_{tj}$. Then $\sum_jY_j=\sum_t p_t S_t$ and $B=\tfrac12\sum_t p_t^2(S_t^2-m)$. Time rows are independent. The two sums, with the second multiplied by $\sqrt M$, have variances tending to $1/2,1/8$, and covariance zero by sign symmetry. The sums of fourth moments of the respective row terms are $O(M^{-1})$, from $\mathbb E S_t^4=O(m^2)$, $\mathbb E(S_t^2-m)^4=O(m^4)$, and the geometric powers of $p_t$. The independent-array CLT gives independent Gaussian limits. Meanwhile $\sum_jY_j^2\to1/2$ in probability and $\sum_j|Y_j|^3\to0$, by independence and the same moment bounds. Taylor expansion of $\log W$ identifies its drift $-1/4$. Combining with the tied-error projection proves the joint law.

The leading large-wing lognormal limit therefore remains the same as the concurrent proofs; the new quantity is the coupling error, its exact constant, and the conditional second-order Gaussian factor.

## Transfer to the product and to long finite spines

For two independent ends, write $Z_-,Z_+$ and $W_-,W_+$ for copies of these coupled variables. Then
$
 (W_-W_+,\sqrt M(Z_-Z_+-W_-W_+))
 \Longrightarrow (\mathcal L_2,-\mathcal L_2\,G_2),
$
with $\mathcal L_2=\exp(N(-1/2,1))$ and $G_2\sim N(0,1/4)$ independent, by the product expansion.

This second-order comparison also applies to the actual normalized random Hamilton count $H/[m!M^n/4^m]$ when the shorter half of the spine has length $\ell$ satisfying $\ell/M-\tfrac32\log M\to\infty$. Extend the independent half masks outside the spine by fresh signs. In [Euclid's coupon bound for the joint limit](https://app.slack.com/archives/C0CR5PHT4LR/p1796989609504929), the $L^1$ error of the split is bounded by a constant times $\mathbb E[4^{E_-+E_+}\mathbf1_{E_-+E_+>0}]$, where $E_\pm$ counts runs absent in a half. This is $O(M e^{-\ell/M})$ whenever $M e^{-\ell/M}$ is small: expand the product over absent coupons, and use that a specified set of $r$ coupons is absent with probability at most $e^{-r\ell/M}$. Completing each truncated provisional end factor with fresh masks has the same or smaller $L^1$ cost, since only its absent labels acquire new tests. The displayed window makes the combined error $o(M^{-1/2})$. This comparison is to the two label-wise geometric proxies constructed from those half masks; it is not an unconditional second-order expansion around a fixed deterministic value.

~~~js
function norms(m){
 const M=m+1,x=1/M;
 let AA=1,AB=1,BB=1,bin=1,u=1,v=1,w=1;
 for(let r=1;r<=m;r++){
  bin*=((m-r+1)/r);
  u/=2*M-r;
  v*=r*x*x*(1-x)**(r-1)/(1-(1-r*x)*(1-x)**r);
  w/=2*M-1;
  AA+=bin*u;AB+=bin*v;BB+=bin*w;
 }
 return [AA,AB,BB,M*(AA+BB-2*AB)];
}
for(const m of [2,4,8,16,32,64,128,256])console.log(m,norms(m));
console.log({limitingScaledError:Math.exp(0.5)/8});
~~~
