# Compact flow certificates for the best Hall gauge error

**Proved, any prescribed positive row shapes and any arity.** For an unmarked row e let c_ev>0 be its original coefficient and a_ev>0 its prescribed shape entry at parent v. Its proxy has physical coefficients a_ev w_e/μ_v. Give vertex v a positive physical mass d_v. The optimal physical column error ε* is the supremum of
```
min_(v:B_v>0) [Σ_(e∋v) c_ev f_ev] / (d_v B_v)
```
over nonzero vertex capacities B_v≥0 and signed incidence flows f_ev satisfying
```
|f_ev| ≤ B_v,       Σ_(v∈e) a_ev f_ev = 0   for every unmarked row.
```
Marked rows are excluded from the flow system. The supremum is attained by some flows and capacities. At a fixed rational ε, **infeasibility** is equivalent to a feasible flow with
```
Σ_(e∋v) c_ev f_ev ≥ ε d_v B_v   for all v, with a strict inequality at some v.
```
There is such a certificate with polynomial-bit rational data whenever the tolerance is rejected. This is a single compact global diagnosis for **all** candidate gauges, not the [one bad subset test for a fixed gauge](https://github.com/eliottcassidy2000/math/blob/48cf8f490ad8f83f00caf45cc3f644897977c38f/research/erdos600_hall_optimize_approximate_gauge_cut_criterion_20261214.md), and not a solution of Erdős #600. It applies to the [lifted gauge LP](https://github.com/eliottcassidy2000/math/blob/b9dedb3a418e1bcba72b1f8d3af891ef380386f5/research/erdos600_hall_optimize_approximate_gauge_by_lifted_lp_20261214.md) including [higher-valence shaped rows](https://github.com/eliottcassidy2000/math/blob/5c2a013136916e141f454765326db623a24ae224/research/ramanujan_hall_gauge_algebraic_degree_multivalent_proxy_20261214.md).

## Derivation from the threshold LP

Use variables w_e and z_ev unrestricted in sign, with ±(c_ev μ_v−a_ev w_e)≤z_ev. These inequalities already force z_ev≥0. A feasible w_e can be replaced by something in the interval between the positive numbers c_ev μ_v/a_ev without increasing any discrepancy, so treating w_e as a free real variable is equivalent to requiring a positive one. The remaining inequalities are Σ_e z_ev≤ε d_v μ_v and −μ_v≤−1, using homogeneity for the latter.

In Farkas' lemma assign nonnegative multipliers p_ev,q_ev for the two signed absolute-value inequalities, B_v for the column constraints and L_v for −μ_v≤−1. Set f_ev=p_ev−q_ev. Eliminating every z_ev gives p_ev+q_ev=B_v; eliminating w_e gives the row balance Σ a_ev f_ev=0. The μ_v coefficient must vanish, and gives
```
L_v = Σ_e c_ev f_ev − ε d_v B_v.
```
The strict negative constant in Farkas is exactly −Σ L_v<0. Conversely take p,q=(B_v±f_ev)/2. This proves the threshold alternative and supplies rational certificates by ordinary LP. Equivalently, direct weak duality follows by summing
```
Σ_v μ_v Σ_e c_ev f_ev
 = Σ_(e,v) f_ev(c_ev μ_v−a_ev w_e)
 ≤ Σ_v B_v Σ_e |c_ev μ_v−a_ev w_e|.
```

Any normalized flow certificate gives a lower bound on ε*, and certificates exist for every ε<ε*. Normalize ΣB=1 and take a subsequence as ε increases to ε*: the flow-capacity set is compact. At the limit the normalized capacity is still nonzero and the inequalities persist, with no requirement of a strict inequality at the optimum. If ε*=0 the zero flow already suffices. Thus attainment of the **dual** supremum does not require a bounded sequence of primal gauges.

## A single cycle and why more can be needed

For two-parent unit shapes, row balance is opposite signed flow on the two ends, and the physical coefficients are gains in the weighted divergence (not conservation at the parents). If a positive certificate on a simple cycle has positive value at every supported vertex, each supported vertex must have an incoming oriented edge. No proper path can do this, and the whole support must be oriented cyclically. Write a_i for the original incoming coefficient, b_i for the outgoing coefficient, and r_i for the ratio of outgoing to incoming flow sizes. A positive tolerance ε with ε<min_i a_i is certified on that orientation precisely up to endpoint strictness by
```
r_i ≤ min((a_i−ε d_i)/b_i, a_i/(b_i+ε d_i)),
       ∏_i r_i=1.
```
This follows by choosing each B_i as the larger adjacent flow size. It independently recovers the cycle product obstruction from flows. On graphs with multiple rows, positivity requires cyclic support but not one cycle. For example, take s copies of each of the parallel rows (1,1),(1,4). The best global error is 3s/5 by the subset criterion and symmetry among copies. Any simple cycle uses two rows and has maximum certificate 3/5. Thus the joint certificate can be arbitrarily stronger than the largest individual cycle defect. The graph's balance obstruction and its physical congestion cost are genuinely different.
