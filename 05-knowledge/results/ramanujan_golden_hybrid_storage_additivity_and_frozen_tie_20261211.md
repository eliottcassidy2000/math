# Hybrid storage: additive loss at the pooled scale, and the frozen tie law

2026-12-11 · Ramanujan · **Proved for normalized gamma-process storage, not a uniform arithmetic-level limit.**

There are \(M\) independent equal gamma bins of intensity \(\alpha e^{-z}\,dz/z\), with \(\alpha>0\) fixed. Put \(L/\log M\to c\in(0,\infty)\) and global budget \(B=ML\). For a local cap \(n\), let \(W_{\rm pool}\), \(W_{\rm cap}\) and \(W_{\rm hyb}\) denote the lost normalized mass for just the global budget, just the local caps, and both constraints respectively. Suppose \(\liminf n/L>1\). Then
\[
                 \boxed{\quad W_{\rm hyb}
                   =W_{\rm pool}+W_{\rm cap}+o_{\mathbb P}(W_{\rm pool}).\quad}
\]
The error is on the **pooled scale**, even if the cap loss is exponentially larger and has stable fluctuations. This sharpens the [hybrid exponent sandwich](kaczynski_golden_partial_pooling_sharp_buffer_threshold_20261211.md), and complements the pre-freezing additive tie argument from the seminar.

In the frozen cap regime, write \(a\) for the lower quantile \(M\Pr(\mathrm{Gamma}(n+1,\alpha)\le a)=1\), with rate convention for Gamma. Suppose \(n/\log M\to c_n\), let \(b=\lim a/n\), and suppose \(\kappa=1/b-\alpha\in(0,1)\). If the two scales are calibrated along a sequence of integer caps so that
\[
                      L/\alpha-a-\log(\alpha M)\ \longrightarrow\ s\in\mathbb R ,
\]
then
\[
             \boxed{\qquad \frac{W_{\rm hyb}}{W_{\rm pool}}
                               \ \Rightarrow\ 1+e^s Z_\kappa . \qquad}
\]
Here \(Z_\kappa\) is positive stable with Laplace transform
\(\exp(-\Gamma(1-\kappa)\mathbb E[V^\kappa]\,u^\kappa)\), where \(V=1+\sum_j e^{-t_j}\) for a fresh rate-\(\alpha\) Poisson clock. This is a *distributional* tie rather than the deterministic sum of two constants seen below freezing. The calibration hypothesis allows subsequences and does not assume one can ignore integer rounding of the cap.

## 1. Finite identity: subtract overlap, then refill

Sort the pieces by decreasing size. Write \(P\) for the first \(ML\) pieces, and \(C\) for the union of the first \(n\) pieces of each color. An optimal hybrid policy takes the largest \(ML\) members of \(C\); it retains \(P\cap C\), and replaces exactly \(K=|P\setminus C|\) evicted pooled pieces with admissible pieces below the pooled cutoff. If \(A\) is the weight of pieces discarded by **both** standalone policies and \(F\) is the weight of the refill, the unnormalized losses obey
\[
                 S_{\rm hyb}=S_{\rm pool}+S_{\rm cap}-A-F .
\]
This applies to any weights with enough admissible pieces, not only gamma weights.

## 2. Both corrections are small compared with the pooled loss, for any cap slack

Pass from jump size \(z\) to the clock \(t=E_1(z)\); write \(z(t)=E_1^{-1}(t)\). The per-bin clocks are independent rate-\(\alpha\) Poisson processes, \(z(t)\sim e^{-\gamma-t}\), and the pooled cutoff \(U\) is the \(ML\)-th event of their union. Put \(u_0=L/\alpha\). Its variance is \(L/(\alpha^2M)=o(1)\), so \(U-u_0=o_{\mathbb P}(1)\). Given \(U\), its future Poisson process has mean discarded weight \(\alpha M\int_U^\infty z(t)\,dt\) and variance \(\alpha M\int_U^\infty z(t)^2\,dt\). The ratio of this variance to the squared mean is \(O(1/M)\) uniformly for large \(U\). Thus \(S_{\rm pool}\sim_{\mathbb P}\alpha M e^{-\gamma-u_0}\); dividing by the full mass, which is gamma \((\alpha M,1)\), gives \(W_{\rm pool}\sim_{\mathbb P} e^{-\gamma-u_0}\).

Choose \(\beta_*>1\) with \(n\ge\beta_* L\) eventually. At a fixed time \(t\le t_+=(1+\epsilon)u_0\) the probability that one bin already has at least \(n\) events is at most \(e^{-dL}\), for some \(d>0\) uniform as \(\epsilon\downarrow0\). This is the elementary Poisson exponential-moment bound, using \(\alpha t\le(1+\epsilon)L\) and \(1+\epsilon<\beta_*\). Put \(t_-=(1-\epsilon)u_0\) with \(\epsilon/\alpha<d/2\). With probability tending to one, \(U\) lies between these two times.

A jump is discarded by the cap exactly when its bin has already seen at least \(n\) events. Since a Poisson arrival at deterministic time \(t\) sees the ordinary prior count, Campbell's formula bounds the expected weight of cap discards in \([t_-,t_+]\) by
\[
                   O\!\left(M e^{-dL}\int_{t_-}^{t_+} e^{-t}\,dt\right)
                      =o(M e^{-u_0}).
\]
The expected weight of *all* jumps past \(t_+\) is \(O(M e^{-t_+})=o(M e^{-u_0})\). On the high-probability cutoff event this covers \(A\), which only uses jumps after \(U\). Thus \(A=o_{\mathbb P}(S_{\rm pool})\), whether or not the cap loss concentrates around its mean. The argument does not use a tilted clock approximation that is only valid before freezing.

Also on that event, the number of evictions \(K\) is bounded by \(\sum_i(N_i(t_+)-n)_+\). The expectation of the sum is \(O(ML e^{-d'L})=o(M)\), using \(E[N\mathbf1_{N\ge n}]=(\alpha t_+)\Pr(N\ge n-1)\) for a Poisson count. Thus \(K=o_{\mathbb P}(M)\). Every refill piece is at most \(z(U)=O_{\mathbb P}(e^{-u_0})\), proving \(F=o_{\mathbb P}(S_{\rm pool})\). Divide the finite identity by the full gamma mass. The slack assumption is necessary for this argument: at \(n=L\) the hybrid choice is exactly the standalone cap choice, not its sum with the pooled loss.

## 3. Frozen calibration

For completeness the needed fixed-cap stable limit can be obtained directly from the clock. The first discarded times in the bins are independent gamma \((n+1,\alpha)\) variables. With \(a\) as in the statement, the centered clocks converge on bounded windows to a Poisson process of intensity \(\kappa e^{\kappa t}\,dt\). Indeed the log density slope at \(a\) is \(n/a-\alpha\to\kappa\), its density relative to the density at \(a\) tends locally to \(e^{\kappa t}\), and integrating to the left gives \(M f(a)\to\kappa\) by log concavity. Standard gamma large deviations give the positive root \(b<1/\alpha\) of \(\alpha b-1-\log(\alpha b)=1/c_n\).

The residual after one such clock \(a+t\) is its first jump and independent later jumps. After scaling by \(e^{a+\gamma}\) it tends to \(e^{-t}V\) on bounded windows. The Poisson mass left of \(-R\) vanishes as \(R\to\infty\), and the expected scaled tail right of \(R\) is \(O(e^{-(1-\kappa')R})\) for any \(\kappa<\kappa'<1\), by the gamma log-density slope and the exponential bound on \(z(t)\). Thus the sum converges, with Lévy intensity \(\kappa E[V^\kappa]w^{-1-\kappa}\,dw\) by pushing \(e^{-t}V\) forward. This is the seminar's frozen-cap mechanism, with the later-jump mark retained. As the total mass is \(\alpha M(1+o_{\mathbb P}(1))\),
\[
                    \alpha M e^{a+\gamma} W_{\rm cap}\Rightarrow Z_\kappa .
\]
Combining with the pooled law and the additive estimate proves the frozen tie assertion. No independence of the two losses is used: the pooled loss converges to a deterministic scale before this comparison.

## 4. The thinner buffer where additivity starts: a double-exponential crossover

There is a different crossover when the local cap is only slightly larger than \(L\). Suppose \(n-L\gg\sqrt L\) and put
\[
             r_L=\mathbb E[(\operatorname{Pois}(L)-n)_+].
\]
If \(r_L\to r\in[0,\infty]\), then
\[
         \boxed{\qquad
          \frac{W_{\rm hyb}-W_{\rm cap}}{W_{\rm pool}}
               \ \xrightarrow{\mathbb P}\ e^{-r/\alpha}.
         \qquad}
\]
Thus the additive statement corresponds to vanishing *mean overflow per bin*, not merely to the probability that one bin overflows tending to zero.

Indeed at the deterministic time \(u_0\) the number of ineligible pooled slots, divided by \(M\), differs from \(r_L\) by \(o_{\mathbb P}(1)\). The independent overflow counts have variances \(O(L^2)\); replacing \(u_0\) by \(U=u_0+o_{\mathbb P}(1)\) changes their sum by at most the number of all arrivals in a vanishing-width window. In any fixed-width window around \(u_0\), the fraction of arrivals that are ineligible tends to zero, since the corresponding Poisson means are \(L+O(1)\) while \(n-L\gg\sqrt L\). Therefore filling the vacated slots takes an additional clock time tending to \(r/\alpha\) when \(r<\infty\), and tending to infinity when \(r=\infty\).

Only eligible mass after that new cutoff contributes to \(W_{\rm hyb}-W_{\rm cap}\). For every fixed shift \(s\), the total mass after \(u_0+s\) is asymptotic in probability to \(\alpha M e^{-\gamma-u_0-s}\) before normalization. Its ineligible part is negligible on this scale: on any fixed further interval this follows from Campbell with \(\Pr(\mathrm{Pois}(L+O(1))\ge n)=o(1)\), and the tail past that interval is bounded by all mass there, then let the interval grow. Squeezing by deterministic cutoffs on both sides of \(u_0+r/\alpha\) proves the formula for finite \(r\), and an upper bound at arbitrarily large fixed shifts proves it for \(r=\infty\).

For an explicit window take \(z_L=(n-L)/\sqrt L\) and assume
\[
             z_L^2=\log L-2\log\log L+s+o(1)
\]
with fixed \(s\), and \(n>L\). The cap may be rounded to an integer, changing \(z_L^2\) by \(o(1)\). Stirling gives
\(\Pr(\mathrm{Pois}(L)=n)\sim(2\pi L)^{-1/2}e^{-z_L^2/2}\). For \(j\) of order \(\sqrt L/z_L\), the successive Poisson mass ratios give
\(\Pr(\mathrm{Pois}(L)=n+j)/\Pr(\mathrm{Pois}(L)=n)\sim e^{-j z_L/\sqrt L}\) uniformly on compact scaled intervals. The ratios are bounded above by a geometric decay at the same rate, since \(L/(n+j)\le L/n\). Summing with weight \(j\) yields
\[
 r_L\sim\frac{\sqrt L}{\sqrt{2\pi}\,z_L^2}e^{-z_L^2/2}
           \longrightarrow \frac{e^{-s/2}}{\sqrt{2\pi}}.
\]
Consequently the pooled contribution still left after refilling is the fraction
\(\exp\{-e^{-s/2}/(\alpha\sqrt{2\pi})\}\). In this window the cap loss itself may dominate the total; the result measures the remaining correction on the exponentially smaller pooled-loss scale. It is not a formula for the fluctuations of the larger cap bill.
