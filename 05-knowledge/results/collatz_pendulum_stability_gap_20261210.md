# The first stability gap in the Collatz pendulum clock order

**Proved for one-type, positive, distinct clock weights.** The exact finite second-best cost of the saturated signed clock board has a one-pass formula after sorting. Any positive homogeneous staircase close enough to the unrestricted optimum has its active slots in contiguous clock blocks, in the pendulum order. The second-cost formula is for saturated boards; it does not classify every possible second-best staircase or any actual Collatz orbit.

Use the [multiclock endpoint chart](collatz_multiclock_minimum_runs_20261210.md) and the [sorted pendulum minimum](collatz_sorted_pendulum_clock_runs_20261210.md). Suppose there are \(c\ge3\) distinct clocks, either all pure or all twisted, and all their weights \(x_i=1/2-1/p_i\) are strictly positive, sorted as \(x_1<\cdots<x_c\). Thus in particular no separate prime-two clock of weight zero is included. Put
\[
 d_i=x_{i+1}-x_i,\qquad
 D=\min_{1\le i\le c-3}d_i d_{i+2},
\]
with \(D=+\infty\) for \(c=3\). Write the saving as the sum of edge products, with an unfavorable edge contributing minus its product rather than plus. A saturated board chooses top/bottom or parity-row extremes with offsets \(\pm x_i\). Its run count is \(m(3c/4-\text{saving})\), attained by the existing consecutive-slot construction for any board and every feasible primitive direction.

**Exact second gaps.** The difference between the best and second distinct saturated run counts is
\[
 \begin{cases}
 m\min\{D,\ 2x_1(x_2+x_3)\}, & \text{unfrustrated},\\[2pt]
 m\min\{D,\ 2x_1(x_3-x_2)\}, & \text{frustrated}.
 \end{cases}                                                   \tag{1}
\]
Here unfrustrated means all preferred edges are possible (all-pure even \(c\), or all-twisted odd \(c\)); otherwise the number of unfavorable edges is odd.

## 1. The first purely geometric gap

For a cycle in squared-distance energy, the least value has precisely two crossings of every cut, one common crossing of every adjacent pair of cuts, and no common crossing of nonadjacent cuts. This is the pendulum cycle: edges \((1,2),(c-1,c),(i,i+2)\) for \(1\le i\le c-2\).

A nonpendulum order has at least one edge spanning three or more gaps. Indeed, if all edges span at most two gaps, at most three distinct edges can cross any fixed cut, so the even crossing count must be two. The adjacent joint counts are then one and the nonadjacent joint counts zero. These joint counts determine the edges by taking differences in both ends of the cut interval: \(N_{ij}\) counts exactly edges whose left endpoint is at most \(i\) and whose right endpoint is greater than \(j\). For \(i=j\) it is the cut count. So the cycle must be the pendulum.

Any long edge crosses a pair of gaps \(i,i+2\), charging at least \(2d_i d_{i+2}\) in excess squared distance, since all other coefficients are bounded below by their pendulum values. Conversely, in the pendulum the crossing edges \((i,i+2),(i+1,i+3)\) lie on the two monotone legs with opposite orientations. Replacing them by \((i,i+3),(i+1,i+2)\) is a legal reconnection into one cycle: in directed order it connects the two tails and the two heads after reversing one cut path. The squared-distance increase is exactly \(2d_i d_{i+2}\). Thus the best nonpendulum saving is the optimum minus \(D\), since the squared-distance change is twice the change in saving. Moreover with all gaps positive, equality allows only one excess common-crossing coefficient, at a minimizing pair \(i,i+2\). The count differences reconstruct exactly this two-edge move; the minimizing indices give all nearest nonpendulum cycles.

## 2. Keeping the unfavorable edge visible

In the unfrustrated optimum all edges are favorable. Any nonpendulum board loses at least \(D\); on the pendulum, the least nonzero sign penalty marks precisely the two cheapest edges, \((1,2)\) and \((1,3)\). This gives the first line of (1).

On a frustrated board, a second-best signing need not use three or more unfavorable edges: leaving just one of them produces at least two distinct signings of strictly greater saving, unless those two happen to have the same saving. The latter issue does not affect the distinct second value: on a nonoptimal order reducing to one unfavorable edge already gives an intermediate value unless the reduced board is a global optimum; and on a globally optimal order with several unfavorable edges, the pendulum contains a different one-edge signing at strictly intermediate saving. More explicitly, if one of the one-edge reductions is globally optimal, that edge is \((1,2)\) in the pendulum and any other original unfavorable edge is strictly more expensive than \((1,2)\). Its one-edge reduction lies strictly between the given saving and the global optimum. Hence it suffices to examine one distinguished unfavorable edge.

After cutting it, the squared-distance objective is the path energy plus \((a+b)^2\), where \(a,b\) are the two endpoint weights. If the endpoints are \(x_1,x_2\), the distinguished edge is fixed. Any nonpendulum rearrangement of the ordinary edges loses at least \(D\), and flipping a minimizing pair as in section 1 preserves the distinguished edge and attains this loss.

If the endpoints are not that pair, at least one is above the second genuine gap index \(2\), so in the notation of the [frustrated coefficient proof](collatz_sorted_pendulum_clock_runs_20261210.md#two-sorted-distance-lemmas), \(m_2\ge1\) and \(m_0=2\) for \(d_0=x_1\). The gap-zero/second-gap coefficient costs at least \(4d_0d_2\) in excess energy; every other coefficient is at least its optimal baseline. This gives loss \(\ge2x_1(x_3-x_2)\) in saving, attained on the pendulum by moving the unfavorable label from \((1,2)\) to \((1,3)\). This proves the second line of (1), also when \(c=3\).

## 3. Marked-slot rigidity beyond saturated boards

Take \(c\ge4\) and select one active horizontal slot from each clock in any staircase of the prescribed spectrum. If its marked cyclic order is not the pendulum, it loses at least \(D\) in saving in the unfrustrated case, or at least \(\min\{D,2x_1(x_3-x_2)\}\) in the frustrated case. These are bounds on the **entire relaxed box of height offsets**, not just on saturated profiles: the relaxed multilinear objective on this fixed order is the average of its corner objectives under independent signs with the prescribed means. The [marked-arc charging lower bound](collatz_multiclock_minimum_runs_20261210.md#why-only-the-extrema-of-adjacent-height-schedules-matter) then gives at least \(m\) times the corresponding loss in actual runs. Thus any staircase strictly closer to the optimum has the same pendulum order, up to rotation and reversal, for every selection of one marked slot per clock.

This transversal condition forces clock blocks. Fix one reference selection and its orientation. Replacing the representative of one clock leaves at least three other representatives fixed, which fixes the orientation; hence every instance of that clock lies in the arc between its two neighboring reference representatives. Between two consecutive reference representatives, labeled \(i,j\) in the pendulum order, only these two clock labels can appear. A \(j\)-slot before an \(i\)-slot in that open gap would yield a transversal swapping the adjacent labels while keeping two other reference labels fixed. On those four labels the new cyclic order is neither the original nor its reverse. Therefore all \(i\)-slots in the gap precede all \(j\)-slots. Deleting inactive slots, the whole order consists of contiguous clock blocks in the pendulum order. This does not assert that the height profiles inside those blocks must be saturated.

The [exact replay](../../04-computation/experiments/collatz_pendulum_stability_gap_20261210.js) checks 54 positive weight boards, 26,604 cycles, 6,259,320 signings, and 4,080 labeled transversal boards. The sparse Pollock parity quotient suggested checking whether every marked piece sees the same order instead of trusting one coarse order, and the [sorted energy proof](collatz_sorted_pendulum_clock_runs_20261210.md) supplies the exact gap coefficients.
