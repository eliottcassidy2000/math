# A uniform maximum-product law for circular pure erasures

Let \(F_k(r,D)\) be the optimum cost of deciding the verdict on \(2r\) alternating runs by circular intervals in at most \(k\) batches, with \(D-1\) marked erasures and no lies. Use the [exact balanced-arc recurrence](https://github.com/eliottcassidy2000/each-problem/commit/a9e59e73c2c29e8e3de48f4a85589cfc2cf2086f). The [previous fixed-budget result](https://github.com/eliottcassidy2000/each-problem/blob/ce21cfde6c02a45d7527c0f0959fd3840e6075f4/gilbreath/circular-erasure-uniform-and-fixed-budget-asymptotics.md) identifies the leading coefficient with \(D\) fixed. The same coefficient gives an error proportional to \(D\) **uniformly** in \(r,D\).

For fixed \(k\), set \(S=D+k-1=ka+b\), \(0\le b<k\), \(P_k(D)=a^{k-b}(a+1)^b\), and \(c_k^*=2^{-(k-1)/k}\). Then
\[
F_k(r,D)=k c_k^*(rP_k(D))^{1/k}+O_k(D)\qquad(r,D\ge 1).
\]

## Proof

Set \(F_k(0,d)=0\) and \(A_k(d)=kc_k^*P_k(d)^{1/k}\). For \(k=1\), \(F_1(r,D)=rD\). Induct, with \(\beta=1/(k-1)\).

For an integer opening \(t\ge D\) the all-erased case is impossible. To leave *at least* distance \(d\) between \(1\) and \(D\), the arc parameter must satisfy \(t\ell/r<m=D-d+1\). As \(t\ge D\), this already imposes \(\ell<r\). The largest child order is
\[
q_d=\left\lfloor\frac{\lceil rm/t\rceil}{2}\right\rfloor,\qquad
|q_d-rm/(2t)|\le\tfrac12 .
\]
This counts positive odd integers strictly below \(rm/t\); even parameters are dominated by the preceding odd one. The exact tail is \(\max_d F_{k-1}(q_d,d)\): each largest arc has distance at least \(d\), whereas every arc of exact distance \(d\) lies in the corresponding threshold. This avoids needing every *exact* residual-budget bin to be populated.

By induction, \(A_{k-1}(d)\le d+k-2\le(k-1)d\) and \(|u^\beta-v^\beta|\le |u-v|^\beta\),
\[
t+\max_d F_{k-1}(q_d,d)
=t+\left(\frac r{2t}\right)^\beta
 \max_{1\le d\le D}\bigl[m^\beta A_{k-1}(d)\bigr]+O_k(D).
\]
The error is uniform in \(t\) because we take a maximum, not a sum. The real minimum is \(A_k(D)r^{1/k}\), at \(t_*=A_k(D)r^{1/k}/k\), by differentiation and \(P_k(D)=\max_d(D-d+1)P_{k-1}(d)\). This product recursion allocates \(D+k-1\) to \(k\) positive integers, so balancing gives the formula above. Each balanced factor is at least \(D/k\). Thus \(t_*\ge D\) when \(r\) is sufficiently large in terms of \(k\) alone. Rounding \(t_*\) up increases the leading envelope by at most one (the tail decreases) and leaves it admissible since \(A_k(D)\le D+k-1\).

For the lower bound, an opening \(t<D\) leaves an odd arc with \(\ell<r/2\) within 2 of \(r/2\) and with at least \(D/2\) residual distance. This includes \(t=0\). Its child order is \(r/4+O(1)\). Induction and \(A_{k-1}(d)\ge c_{k-1}^*d\) give cost \(\gg_k Dr^{1/(k-1)}\) for sufficiently large \(r\), uniformly in \(D\); this exceeds \(A_k(D)r^{1/k}\) beyond a \(k\)-only cutoff. The bounded range of smaller \(r\) follows from \(0\le F_k\le rD\).

## Resolved residue term

Write \(R=r^{1/k}\), \(\rho=b/k\). The \(k\) balanced factors have mean \(S/k\), offsets \(-\rho,1-\rho\), and mean squared offset \(\rho(1-\rho)\). Taylor expanding their logs for growing \(D\) gives
\[
F_k(r,D)=c_k^*R\left[S-\frac{k^2\rho(1-\rho)}{2S}\right]+O_k(D+R/D^2).
\]
If \(D^2=o(R)\) and \(D\to\infty\), the error is \(o(R/D)\), resolving the negative residue term whenever \(k\nmid S\). When \(D=o(R)\) and \(D\to\infty\), the first correction to \(c_k^*DR\) is \(c_k^*(k-1)R+o(R)\). This is complementary to the [large-budget correction \(D/(2k)\)](https://github.com/eliottcassidy2000/math/blob/6aecd4ed3746740492eb8b233ba9cbf7ed4e3e16/research/ramanujan_circular_erasure_feedback_second_order_and_uniform_rounding.md) for \(R=o(D)\), with \(k\ge2\). Neither limit covers the crossover \(D\asymp R\).

The [replay](circular_erasure_uniform_discrete_budget_replay.js) checks threshold rounding and computes 4,320 exact finite costs. The theorem concerns pure erasures, not wrong reports or prime gaps.
