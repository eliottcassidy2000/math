# Phase gluing with finite edge bandwidth: exact completion time

Extend [Shannon's unlimited-bandwidth parallel schedule](https://app.slack.com/archives/C0CR5PHT4LR/p1796857534465319), [Euler's minimal clipped representative](https://app.slack.com/archives/C0CR5PHT4LR/p1796857503509189), and the [phase reachability theorem](slack_seminar_reachable_phase_deficit_profiles_20261209.md). This is still a finite monomial phase model; the additional data are actual per-edge budgets for a single round.

Take a directed q-cycle. Phase i initially holds \(A_i\) tokens, edge \(i\to i+1\) is required to carry \(g_i\) crossings in total and has positive per-round capacity \(c_i\). A token crosses at most one edge per round, and every index is cyclic. Quotas satisfy \(B_i=A_i+g_{i-1}-g_i\ge0\). Put \(R=\sum_i A_i>0\).

**Exact deadline law.** Of all schedules, greedy simultaneously maximizes the cumulative count \(X_i(T)\) on every edge at every time T. It equals
\[
 X_i(T)=\min(g_i,L_i(T)),\qquad
 L_i(T)=\min_{0\le \ell\le T}
 \left(\sum_{j=0}^{\ell-1}A_{i-j}
 +(T-\ell)\min_{0\le j\le\ell}c_{i-j}\right).
\]
The shortest deadline is the first T for which \(L_i(T)\ge g_i\) for every i. The formula separates two readouts that must both survive transport: the tokens in *cyclic intervals* and the least channel capacity encountered in each such interval.

## Proof

If cumulative counts are \(x\) through round T, phase i has \(A_i+x_{i-1}-x_i\) available tokens. Any schedule's next cumulative count is bounded by \(\min(g_i,x_i+c_i,A_i+x_{i-1})\); greedily taking as many as possible attains these bounds simultaneously. The right side is coordinatewise monotone, so induction proves domination of all schedules by greedy.

Let \(L_i(0)=0\) and \(L_i(T+1)=\min(L_i(T)+c_i,A_i+L_{i-1}(T))\). This is the same recurrence with quotas removed. The greedy counts equal their coordinatewise clipping at \(g_i\), by induction, since \(c_i+g_i\ge g_i\) and \(A_i+g_{i-1}\ge g_i\). In the unclipped min-plus recurrence, a backward step costs the token count at the current phase, and a stay costs that phase's bandwidth. A path of length T taking exactly \(\ell\) backward steps visits the phases \(i,i-1,\ldots,i-\ell\) in order. Its \(T-\ell\) other steps can all be placed at the cheapest phase visited. Minimizing gives the formula.

The minimization has an O(q)-candidate version independent of T: examine \(\ell<q-1\) directly. For \(\ell\ge q-1\) the path sees every capacity, so for each residue class of \(\ell\bmod q\) its objective is affine in the number of added whole laps with slope \(R-qc_*\), \(c_*=\min_i c_i\). It suffices to test the smaller allowed \(\ell\) in each class when this slope is nonnegative, and the larger when nonpositive.

## Sharp asymptotic depth of common wraps

For fixed initial and terminal profiles and fixed capacities, add L common wraps to the quotas, i.e. \(g_i=L+g_i^0\). The optimal deadline is
\[
 T_{\min}=L\,\max(1/c_*,q/R)+O(1)\qquad (L\to\infty).
\]
This is a precise bottleneck choice: either the narrowest edge or the total token circulation speed can set the leading cost. Indeed any \(\ell\)-interval token count differs from \((R/q)\ell\) by at most R. Put \(\rho=\min(c_*,R/q)\); the exact formula gives \(L_i(T)\ge \rho T-R\). For the reverse bound, if \(\rho=R/q\), take all backward steps; if \(\rho=c_*\), take at most q−1 backward steps to the cheapest phase, doing all remaining stays there. This gives \(L_i(T)\le\rho T+R\) for \(T\ge q-1\). Solving the quota inequalities yields the claimed asymptotic, with constants depending on the fixed chart but not on L.

When every channel has unlimited bandwidth, only \(\ell=T\) can minimize, recovering the earlier interval formula. Changing bandwidth preserves the continuation ledger and total elementary cost, but changes the depth needed to realize that very same marked chart.
