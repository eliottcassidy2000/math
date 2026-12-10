# Spare slots do not lower the second Collatz run gap

**Proved for positive one-type clock spectra.** Fix \(c\ge4\) distinct odd-prime clocks all pure or all twisted, with prescribed optimal omitted spectrum and clock \(m\). In every feasible primitive direction \((A,B)\), \(A,B\ge c\), the actual best and second distinct run counts differ by
\[
                            m\min(D,S,U,G).
\]
Here \(D,S,U,G\) are exactly the order, sign, one-amplitude, and height-boundary defects of the [minimal-width theorem](collatz_minimal_width_second_run_20261210.md). In particular this gap no longer requires \(A=c\), and it uses the same \(G\) even when \(B=c\) and a height-boundary gap is geometrically impossible. In that case one idle slot replaces the missing-touch construction. This concerns positive homogeneous endpoint staircases, not behavior of individual Collatz orbits.

The proof also identifies every minimizing chart: it has no idle horizontal slots. The active slots form nonempty contiguous copies of the \(c\) saturated phase functions, in the optimal pendulum order; slot widths and those phase functions must attain the usual touching extrema. Repeating a clock inside its block copies its *entire* relative height function, not just its histogram.

## 1. What the marked-arc estimate forces

Write \(r_*\) for the optimum and \(\delta=\min(D,S,U,G)>0\). Take an arbitrary chart having \(r<r_*+m\delta\). Pick any one active horizontal slot per clock and read their successive heights as in the [marked-arc lower bound](collatz_multiclock_minimum_runs_20261210.md#why-only-the-extrema-of-adjacent-height-schedules-matter). The marked arcs partition the physical horizontal transitions; the marked endpoint probabilities give a lower bound on rises across those arcs. Unlike at width \(c\), the lower bound need not be exact.

Nevertheless the proof of the [four defects](collatz_minimal_width_second_run_20261210.md#2-any-defect-costs-at-least-the-stated-minimum) is a bound on the **marked endpoint scores**, using only the mass granularity, the cyclic order, and which adjacent extrema touch. It therefore applies verbatim to each choice of one slot per clock. If its marked scores were suboptimal they would already cost at least \(m\delta\) in actual runs, a contradiction. So every possible choice has the saturated optimal signing, the pendulum order, and a touch at every marked boundary. This argument also works for \(B=c\), since an infeasible marked defect cannot invalidate a lower bound obtained on a larger relaxation.

By the [transversal rigidity argument](collatz_pendulum_stability_gap_20261210.md#3-marked-slot-rigidity-beyond-saturated-boards), deleting inactive slots leaves contiguous clock blocks in the pendulum order. Put the coordinate cut between two different blocks so that none straddles the seam (shifting the clock origin in the usual way). Fix representatives of the preceding and following blocks of a given type. Varying its representative forces the same minimum and maximum in every active slot of its block: these are respectively the predecessor's maximum and the successor's minimum, by touching. The two heights have the same masses in every repeat as well. For a twisted slot the unconditional masses of the two heights are both \(1/2\), by parity swap. For a pure slot, the fixed neighbors pin the saturated phase choice: the optimum signs are unique up to simultaneously reversing every clock, and the other representatives have not changed. Within the block the height functions are pointwise ordered by monotonicity, with the same mean, so they are identical at every \(k\).

## 2. An idle plateau costs a run, but only on one extreme event

An inactive slot is constant in the pure chart, or at most parity-dependent in the twisted chart, since it has no odd-clock coordinate. It cannot sit between active slots of a single block: even in each parity row the identical nonconstant functions on both sides take both extrema, so no constant height can lie between them pointwise. In the gap between two distinct blocks, any inactive slot must sit at their shared touching height \(h_i\). This holds in each parity row separately even at the shifted seam, since each of the two endpoint profiles takes both its extrema in each parity row. Thus all inactive slots in the same gap form one constant plateau.

Let \(P_i\) be the marked touch probability at this gap (left at its maximum and right at its minimum). The extra cost of a plateau is not \(P_i\), but rather
\[
          Q_i=\Pr(\text{left at its minimum and right at its maximum}),
\]
which splits an originally single rise into two. There is no other change: the plateau is between the endpoints, and it inserts two rises precisely when both inequalities are strict. Extra copies of the same plateau do not change this tax. Consequently whenever every marked choice is optimal, the exact run count is
\[
                         r_*+m\sum_{\text{gaps with idle slots}}Q_i.
\]
For pure clocks the relevant masses are positive and \(Q_i\ge1/(p_i p_j)\ge1/(p_{c-1}p_c)=G\). On the favorable edge \((c-1,c)\), a global phase toggle realizes this lower bound for \(Q_i\). For twisted clocks, swapping both parity rows interchanges the \(P_i\) and \(Q_i\) events even at the seam, so \(Q_i=P_i\) and their smallest value is the twisted \(G\).

Thus a chart with cost strictly less than \(r_*+m\delta\) cannot have any inactive slot. Its blocks consist solely of exact copies, so it has precisely \(r_*\) runs. Conversely such copies of a saturated touching pendulum chart preserve its exact run count (and its spectrum). This also proves the claimed rigidity of minimizing charts.

## 3. Attaining the same four-way bound at every width

The saturated order and sign changes realizing \(D,S\), and the one-step unsaturation realizing \(U\), can be built in the \(c\)-slot chart of the minimal-width theorem and widened by copying active slots. Copying a whole phase within a block neither creates a rise nor changes its contribution to the omitted spectrum.

For the \(G\) term there are two cases. If \(B\ge c+1\), reserve a single positive height gap at the best marked boundary as in the earlier construction; widen all spare horizontal slots by copying, not by introducing any plateaus. If \(B=c\), primitivity forces \(A\ge c+1\). Instead, keep all \(c\) marked touches and insert one inactive constant slot at a boundary attaining \(Q_i=G\), widening any other spare slots with active copies. Section 2 then realizes exactly the required extra \(mG\). Hence the least positive gap is attained in every feasible direction without imposing either \(A=c\) or \(B>c\).

The [integer plateau replay](../../04-computation/experiments/collatz_idle_plateau_exact_second_gap_20261210.js) checks 96 signed boards and 7,428,960 literal relative-height transitions, including pure and twisted frustrated cases. It confirms the minimum plateau tax and its strict positivity. The idea is to distinguish duplicating a fully active phase from holding at the shared extreme; a shared extreme can look harmless in the marked view while doubling a rise in the physical view.
