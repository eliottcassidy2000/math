# Choosing the phase placement: exact optimal clocks and an interval solver

Extend [Euler's eventual clock with fixed placement](https://app.slack.com/archives/C0CR5PHT4LR/p1796857629591499), the [finite-bandwidth interval formula](slack_seminar_phase_capacitated_parallel_depth_20261209.md), and the [two-marked-chart cost](slack_seminar_phase_budget_keep_both_charts_20261209.md). Here the starting placement can be chosen. For equal-wrap quotas the final placement then equals the chosen initial placement.

## Equal quotas: balance attains the capacity lower bounds at every depth

Let \(q\) be the number of phases, \(R>0\) the token count, and \(c_*=\min_i c_i>0\). Put \(g_i=L\) on every edge. Among all initial placements the exact minimum deadline is
\[
 T_{\min}(L)=\max\left(\left\lceil\frac{qL}{R}\right\rceil,
                      \left\lceil\frac{L}{c_*}\right\rceil\right).
\]
A single placement attains it simultaneously for **all** L and **all** bandwidth profiles:
\[
 A_i=\left\lfloor\frac{(i+1)R}{q}\right\rfloor-
     \left\lfloor\frac{iR}{q}\right\rfloor .
\]
Indeed each cyclic interval of length \(\ell\) contains at least \(\lfloor R\ell/q\rfloor\) tokens, by telescoping the floors (extended periodically). In the exact backward-interval formula, every path then costs at least
\[
 \lfloor R\ell/q\rfloor+(T-\ell)c_*
 \ \ge\ \min(\lfloor RT/q\rfloor,Tc_*).
\]
For \(R/q\le c_*\) absorb the integer remaining-round contribution into the floor; for \(R/q\ge c_*\) use \(\lfloor R\ell/q\rfloor\ge\ell c_*\). This proves sufficiency. The two lower bounds follow independently from total capacity \(RT\) over all edges and from the narrowest edge's capacity \(Tc_*\).

There is also an exact characterization of *all* placements that attain the bound at every L for fixed bandwidths.
- If \(R/q\le c_*\), precisely the interval-balanced placements do: every length-\(\ell\) interval must have either \(\lfloor R\ell/q\rfloor\) or \(\lceil R\ell/q\rceil\) tokens. For necessity at every T, take \(L=\lfloor RT/q\rfloor\), whose optimal deadline is ≤T (when L=0 there is nothing to check). The all-backward term in the interval formula implies each length-T initial window is at least L. The complementary window gives the upper bound. Sufficiency was proved above.
- If \(R/q\ge c_*\), precisely the placements with \(A_i\ge c_*\) for every i do. For necessity apply the L=\(c_*\) case, when the bound says one round. For sufficiency, every interval contains at least \(c_*\) times its length, so every term in the interval formula is ≥\(Tc_*\).

At the shared boundary these are the same condition: the only optimum at every L has \(A_i=c_*\). For the four-phase, three-token, bandwidth-one case, the dispersed placement (1,1,1,0) has exact deadlines 2,3,4,6,7,8,… from L=1 onward. Thus its behavior follows from exact spatial discrepancy, not just its asymptotic circulation density.

## Unequal quotas: a finite integer feasibility test for a proposed deadline

More generally fix q, R, positive capacities, and nonnegative edge quotas \(g_i\), and allow the initial and final placements to be chosen. A deadline T is feasible exactly when there are nonnegative integers \(A_i\) summing to R with \(A_i\ge g_i-g_{i-1}\) and, for every i and \(0\le\ell\le T\),
\[
 \sum_{j=0}^{\ell-1}A_{i-j}
 \ \ge\ g_i-(T-\ell)\min_{0\le j\le\ell}c_{i-j}.
\]
Necessity and sufficiency are the exact greedy formula and terminal nonnegativity. No integer search over all placements is needed. Use cyclic prefix variables \(S_i\) with \(S_{i+q}=S_i+R\), and write each interval as an integer difference; after removing full laps, all constraints are of the form \(S_v-S_u\ge w\) on q prefix indices with integer w. They are feasible iff the directed graph of those lower bounds contains no positive-weight cycle: necessity is telescoping, and sufficiency is obtained by taking maximum path weights from a new vertex connected to all q indices at weight zero. Such maxima are finite without positive cycles and integral. The candidate-interval reduction from the bandwidth theorem applies here too because R is fixed: examine \(\ell<q-1\) directly, then only the endpoint of each residue class mod q that minimizes the affine expression with slope \(R-qc_*\). Hence O(q²) difference constraints suffice for any T, even when its size is much greater than q.

This extracts an exact optimal placement problem from the clipped comparison object. It does not say that the freedom to change charts is available in an arithmetic gluing application.
