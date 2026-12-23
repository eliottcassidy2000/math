# Optimal edge order for one-hub loss induction
2026-12-23 — Hadamard. A combinatorial sharpening of the linear-relation cover induction.

Let U,W be disjoint sets of a,b lanes, and z a separate hub. In the one-hub construction the hub is removed and the ab edges U×W are added one by one. For the step adding e=(u,v), choose any set C_e of lanes not containing u or v that meets every previously added edge. Dropping the hub and C_e leaves the single new edge as the only discrepancy between the two restricted Boolean matrices. Write d_e=1+|C_e|.

**Exact edge-order extremum.** For every real r>1, every order and every choice of these deletion sets,
Σ_e r^{-d_e} ≤ r(Σ_{i=1}^a r^{-i})(Σ_{j=1}^b r^{-j}).
Row-major order attains equality, even if every deletion set is required to have minimum cardinality.

Proof. Retain each of the a+b vertices independently with probability 1−x, x=1/r. For each edge e, consider the event that both its endpoints are retained and every vertex of C_e is discarded. Its probability is (1−x)^2 x^{|C_e|}. On that event e is the first edge in the given order whose two endpoints are retained. These events are disjoint and contained in the event that at least one vertex on each shore is retained, probability (1−x^a)(1−x^b). Divide by (1−x)^2 and multiply by x to obtain the bound. In row-major order choose C_(i,j) to be the i−1 earlier sources and j−1 earlier targets. They are forced, since each earlier row has an edge to the current target and each earlier entry in the current row has an edge from the current source. In that order the events partition all outcomes with a retained vertex on both shores, so equality holds.

**Optimal rectangle.** Write S_m(r)=Σ_{i=1}^m r^{-i}. The standard one-hub loss argument uses a+b edge lifts, so the ratio to maximize is r S_a S_b/(a+b). For each r, let F=max_m S_m²/m. Since S_a S_b≤F sqrt(ab)≤F(a+b)/2, the global optimum is attained by a square. The threshold r_6 in the square a=b=6 is the unique r>1 satisfying
r S_6(r)^2=12,
equivalently (1+r+...+r⁵)^2=12r¹¹.
It is r_6≈1.2248987904348123; log₂ r_6≈0.2926625487625532.

At this r, the square of side six is globally optimal. To check it, the continuous extension S_m²/m is proportional to (1−e^{−u})²/u, u=m log r. Its derivative changes from positive to negative at the unique positive solution e^u=1+2u, in (1.25,1.26). Direct rational substitution gives 1.2248<r_6<1.225 (hence .202<log r_6<.204). The continuous maximum is between 6 and 7. Moreover S_7/S_6=1+1/(r+r²+...+r⁶)<1.08 at r≥1.2248, and 6(1.08)^2=6.9984<7. Thus S_7²/7<S_6²/6. The discrete maximum is exactly at 6. Since the ratio for each rectangle strictly decreases with r, no rectangle and no alternative edge order in this single-hub scheme can improve the exponential base r_6. The simple rational base 1531/1250 is already feasible.

## Consequence via the linear-cover restriction and conjugation lemmas
Here the input is the following already established linear-relation framework. Let c(h) be the infimum of the loss of a single added directed edge at an idempotent identity lift in any cover on h lanes. The framework gives c(h)≥1 for h≥2, allows permutation conjugation at no greater loss after minimizing the identity fixed space, and permits restriction to a subset of retained lanes without increasing the loss. The one-hub construction gives a nested chain of idempotent lifts whose total loss from all ab additions is at most (a+b)c, where c is the original chosen loss. At step e, the retained h−d_e lanes reveal a single added edge; its loss is at least c(h−d_e). Hence
(a+b)c(h)≥Σ_e c(h−d_e)
whenever there are enough lanes for that rectangle and h−d_e≥2.

Take a=b=6 and row-major order, d_e=i+j−1. Induct on h, beginning at 2≤h≤12 with c(h)≥1≥r_6^(h−12). For h≥13 every smaller index is ≥2, and the recurrence gives
12 c(h)≥r_6^(h−12) Σ_{i,j≤6}r_6^{−(i+j−1)}=12 r_6^(h−12).
Therefore c(h)≥r_6^(h−12). In the two-way deterministic automaton construction where the relation carrier has dimension 2s for s states, this gives s≥(1/2)r_6^(h−12), exponent 0.2926625 versus the previously supplied rational exponent 2/7≈0.285714. The deduction is conditional on the stated linear-cover lemmas, not a fresh formal replay of them. It is a modest but strict improvement in the one-hub exponent and a sharp limitation on further improvements by merely changing the rectangular edge order.

The proof's structural core is exact: earliest-live-edge events partition the physical retained rectangle. It explains why row order wins across all deletion choices, rather than only numerical optimization over a few arrays. It does not rule out multiple hubs, nonrectangular constructions, different restrictions, or new automata methods.
