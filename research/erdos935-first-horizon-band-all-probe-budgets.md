# All probe budgets: exact first-horizon band from a greedy-path packing

The [common-anchor theorem](https://github.com/eliottcassidy2000/math/commit/9e5b30ad472ef20859d4fcbeffb85eaf4ff9c2cf) settles every horizon when \(k<2r\). [Euler's equality test](https://github.com/eliottcassidy2000/math/commit/d5c1dca732e0c3b41e67aaef4f0c7e6a3c87adbf) shows that fixed schedules do not generally meet the adaptive optimum. Here the fixed optimum on the first feasible band is explicit for **every** \(k\ge r\ge2\), including arbitrarily many disjoint witness chains.

Write \(h=(r-1)\delta\), \(H=L-h\), \(s=e^{-\delta}\), and \(m=\lfloor k/r\rfloor\). For \(0\le H<\delta\), the exact coefficient is
\[
 F_{\mathrm{fixed}}=s^{r-1}
 \begin{cases}
  1, &m=1,\\
  1+(m-1)(1-e^{-H/(m-1)}), &m\ge2.
 \end{cases}
\]
For \(m\ge2\), place \(m\) tight \(r\)-chains whose starts are evenly spaced on \([0,H]\). The relevant number of first searches is the number of disjoint witness chains the bank can afford, not \(k-r+1\).

## A packing equals the number of physical anchors needed

Choose the greedy witness for each inclusion-minimal successful span, in the directed forest of first-eligible successors. Among remaining paths pick one whose terminal has greatest depth in its rooted component (or maximize over all components). Call this terminal an anchor and remove all paths containing it. Any remaining path intersecting the picked path would have to contain the anchor, since the two terminals lie on the same ancestor line above a common point and the picked terminal is at least as deep. Thus picked paths are pairwise vertex-disjoint. They certify that the number of anchors obtained is necessary for any hitting set of the original paths; the counted anchors themselves show sufficiency. In particular there are at most \(m\) anchor groups. This argument works for all horizons and requires no union bound on omitted probes.

In any anchor group, shrink every span to its tight length-\(h\) span through the group's anchor at the same chain position. Its start is \(t_{\mathrm{anchor}}-i\delta\), where \(i\) is the anchor position. All those starts lie in \([0,H]\), so when \(H<\delta\) they must be identical within the group. The original success event is contained in the union event for the resulting at most \(m\) tight spans, whether or not spans from different groups overlap.

For \(n\le m\) ordered starts \(u_1,\ldots,u_n\), their tight-span union coefficient is
\[
 e^{-h}\left[1+\sum_{i=1}^{n-1}(1-e^{-(u_{i+1}-u_i)})\right].
\]
With \(n\ge2\), the gaps sum to at most \(H\), and concavity maximizes the sum at equal gaps covering the full width. The result is nondecreasing in \(n\): inserting another start subdivides a gap, with gain \((1-e^{-a})(1-e^{-b})\) when the parts are \(a,b\). So take \(n=m\). The grid-chain construction uses at most \(mr\) probes; because \(H<\delta\), all starts for \(H>0\) have distinct phases, so the chains are physically disjoint. At \(H=0\) one chain suffices. This attains the upper bound.

## Initial price of not adapting

For \(k>r\), writing \(b=k-r\), the adaptive formula is \(s^{r-1}[1+b(1-e^{-H/b})]\). For \(m=1\) the initial adaptivity gain is \(s^{r-1}H+O(H^2)\). For \(m\ge2\) it is
\[
 \frac{s^{r-1}}{2}\left(\frac{1}{m-1}-\frac{1}{b}\right)H^2+O(H^3).
\]
Thus at the first disjoint threshold the initial loss changes from linear to quadratic, although fixed and adaptive are strictly different for all \(0<H<\delta\). For any higher square layer, use its expiry rate in every exponential and its established rare-event prefactor. This is an exact pulse calculation, not a claim about worst prime blocks.

The [named Collatz first-hit comparison](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42) supplies the first-meeting viewpoint; [Schläfli omitted-cross packings](https://github.com/eliottcassidy2000/math/commit/0b80b06763dbf1d264ac0badd81858f8aaece484) suggest a disjoint packing as a lower certificate for the number of named marks; and the [named leaf thinning](https://github.com/eliottcassidy2000/math/commit/6a03332b888f2f715b7eeb404d0128e29281022e) suggests pruning at the terminal of a deepest surviving path rather than averaging paths at one depth.
