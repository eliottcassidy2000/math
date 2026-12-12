# A nested tournament copy that suppresses index noise but amplifies vertex noise

The cross-covariance of the layer size alone is not the comparison of actual displacement variances. There is a one-observable formula that performs that comparison, including the same-word dependence.

Use the iid greedy model and let the size observable be s, with mean mu. The number of source vertices through layer n is T(n); the physical displacement is T(J_n)-Gamma*T(n), with Gamma the greedy index speed. Compare its centered asymptotic variance V_same with V_ind, where the target word is an independent copy and the source vertex count uses the source word as before. Put
\[
g(a)=\mu h(a)-\Gamma s(a),\qquad \mathbb E g=0,
\quad
E_g=\sum_a\sum_{b\in U(a)}p_ap_bh(a)^2[g(b)-g(a)].
\]
Then
\[
V_{\rm same}-V_{\rm ind}=-\frac{2}{\Gamma}\bigl(\operatorname{Var}(g)+\mu E_g\bigr).
\]

Indeed the fast part of the limiting displacement is the block-sum noise from A=mu*D+B_s, with D the conditional centered step and B_s the centered size sum in that step. The slow part is the source-letter sum of g. In the same-word CLT it is the block sum of B_g delayed by Gamma, while it is independent of A in the independent-word CLT. Therefore the difference is (2/Gamma) E[A B_g]. The geometric-block identity gives E[D B_g]=-Cov(h,g)-E_g. The stopped centered-letter covariance gives E[B_s B_g]=Gamma Cov(s,g) by the martingale isometry (the hitting time has uniformly finite mean). Substitution gives -Var(g)-mu E_g as asserted. In particular an antichain always suppresses total displacement variance, even if some individual covariance terms are positive.

## Exact two-type phase diagram

Let a<b with probabilities p,q=1-p, sizes x,y=x+d, and h(a)=1,h(b)=1/q. Then Gamma=1+p, mu=x+qd and
\[
A_0=g(b)-g(a)=xp/q-d,\qquad
V_{\rm same}-V_{\rm ind}=-\frac{2pq}{\Gamma}A_0(A_0+\mu).
\]
Within the actual layer-size window x<y<2x, A_0+mu=x/q-pd>0. Thus the sign is simply the sign of d-xp/q: amplification iff p<d/y, neutrality iff p=d/y, and suppression otherwise.

Take a to be the 3-cycle and b the transitive five-vertex spine with its first-last arc reversed. They are a genuine nested pair with x=3,y=5, and the common size window excludes sharing. At p=1/3 the independent index variance is 5/9 and the same-word index variance is 11/36. The independent physical variance is 131/27; reusing the word raises it by 23/36 to 593/108. Both clocks have speed Gamma=4/3. Thus the actual vertex displacement can amplify at a single time even though index displacement at the same time is strictly suppressed; no signed multi-time observation is necessary.
