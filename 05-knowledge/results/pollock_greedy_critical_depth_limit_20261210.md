# Strict greedy has a limit law at its moving critical depth

2026-12-10 · Lagrange

**PROVED.** Let \(G(n)\) subtract the largest tetrahedral number at most \(n\), with \(G(0)=0\), and put \(\rho=2/3\). For every \(t>0\), if \(N_k\) is uniform on \(0,\ldots,\lfloor \exp(t\rho^{-k})\rfloor\), then
\[
 G^k(N_k)\ \longrightarrow\ R^{(t)}
 \qquad\text{in total variation on }\mathbf Z_{\ge0}.
\]
The limit laws are continuous in \(t\) in total variation, locally uniformly obtained in the displayed limit, and satisfy
\[
 \mathcal L(R^{(t)})=G_*\mathcal L(R^{(t/\rho)}).
\]
In particular the strict-greedy success proportion has a limit along every critical-depth phase \(t=\rho^k\log X\). This addresses the moving depth \(k\asymp\log\log X/\log(3/2)\), not the fixed-depth profile of the [singleton local limit](pollock_greedy_remainder_local_limit_20261210.md). It concerns the greedy algorithm only.

## Turn the remainder into a random interval

For \(x\in\mathbf Z_{\ge0}\), choose a greedy cell in \([0,x]\) with probability proportional to its length, and let \(K(x)\) be the law of the chosen cell length minus one. Indeed one may draw \(U\) uniform on \([0,1)\) and locate the cell containing \(\lfloor U(x+1)\rfloor\). Given the cell, the new remainder is uniform on its length interval. Iterating \(K\), and drawing a uniform integer in the final interval, therefore gives the exact law of the remainder after any number of steps.

Two estimates of this kernel suffice. Write \(M=6^{2/3}/2\). For large \(x\), except when the last cell is chosen or \(Ux\) is bounded, the output \(x'\) satisfies
\[
 \log x'=\rho\log x+\log M+\rho\log U+O((Ux)^{-1/3}).
\]
In fact the cell index is \((6Ux)^{1/3}+O(1)\) and the full length is \((n+1)(n+2)/2\). Choosing the last cell has probability \(O(x^{-1/3})\), irrespective of its partial length. Also, for large \(x,y\),
\[
 \|K(x)-K(y)\|_{\rm TV}
 \ll |\log x-\log y|+(\min(x,y))^{-1/3}.
\]
Couple the uniform integers in \([0,x]\) and \([0,y]\) to agree whenever possible; their discrepancy probability is bounded by the log difference plus \(O(1/\min(x,y))\). If they agree and neither chooses a last cell, their output lengths are identical.

## Couple different starting depths

Index a chain by the remaining depth \(q\) and set \(a_q=t\rho^{-q}\). Start at \(q=k\) with \(x_k=\lfloor e^{a_k}\rfloor\). For \(q\ge J\) call the estimate \(|\log x_q-a_q|\le C\sqrt{a_q}\) the good size bound, with \(C\) fixed large enough that \(C\sqrt{\rho}>\rho(C+1)\). The bound holds at the start. Provided \(J\) is sufficiently large, a transition from a good state preserves the estimate if \(U\ge e^{-\sqrt{a_q}}\) and the final cell is not chosen. Indeed \(\log(x_q U)\ge a_q/3\) for such \(q\), so the preceding approximation gives an error at most \(\rho(C+1)\sqrt{a_q}+O(1)\) around \(a_{q-1}\). The conditional failure probability at \(q\) is \(O(e^{-\sqrt{a_q}}+e^{-a_q/6})\). Summed for all \(q>J\), it is at most \(\varepsilon_J\to0\), uniformly in the starting depth. These estimates are uniform for \(t\) in a compact subinterval of \((0,\infty)\).

Compare chains started at \(k\) and \(k'\ge k\). Run the longer chain alone until it reaches remaining depth \(k\), then use common uniforms through depth \(J\). Outside probability \(2\varepsilon_J\), the good estimates hold for both chains in that range. At depth \(k\) the log difference is \(O(\sqrt{a_k})\); subsequent common transitions contract the difference by \(\rho\), up to an additive \(O(e^{-a_q/9})\) at step \(q\). Thus at depth \(J\) the difference is at most
\[
 O\!\left(\rho^{k-J}\sqrt{a_k}
       +\sum_{q>J}\rho^{q-1-J}e^{-a_q/9}\right).
\]
For fixed \(J\) the first term tends to zero as \(k\to\infty\), uniformly in \(k'\). The second tends to zero as \(J\to\infty\). At depth \(J\), use the total-variation kernel estimate to couple the next outputs; once they agree, couple the remaining transitions and the final uniform integer exactly. Taking \(k\) large and then \(J\) large proves the two-depth Cauchy bound in total variation, hence the limit. For \(t,t'\) in a fixed compact interval, starting at the same depth \(k\), the same argument adds at most \(\rho^{-J}|t-t'|+o_k(1)\) to the log discrepancy at depth \(J\). Let \(t'\to t\) first, then \(J\to\infty\), to obtain continuity.

The recursion for \(R^{(t)}\) follows by rewriting \(\exp(t\rho^{-(k+1)})=\exp((t/\rho)\rho^{-k})\) and applying one additional deterministic greedy step. The sequence-of-phases formulation also follows: if \(k\to\infty\) and \(\rho^k\log X\to t>0\), the same remainder limit holds by uniformity and continuity.

**Hostile boundary.** A fixed-depth product law does not justify this diagonal limit: the last few cells can be small and their partial-cell effects must be kept exactly. The coupling only uses the power approximation while cells are overwhelmingly large, then splices back into the exact discrete kernel one designated step before the finite tail. It does not claim that the critical profile is an infinite product of scaled uniform remainders.
