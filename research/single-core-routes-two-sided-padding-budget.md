# Exact two-sided padding budget for decorated one-core tournament routes

A one-core board is a tournament whose SCC order is a prefix of singleton components, one strong component of order at least three, and a suffix of singleton components. Under a prescribed flip route suppose every step is presented as a finite local gadget
```
(p_t prefix singletons) ⊕ C_t ⊕ (q_t suffix singletons)
       -> by one arc reversal
(p'_t prefix singletons) ⊕ C_(t+1) ⊕ (q'_t suffix singletons).
```
Only the core labels requiring identification between consecutive gadgets are marked; exterior ranks, not absolute names throughout the route, specify which padding is used. Any unconsumed padding outside this gadget stays in place. This distinguishes the exact lift of a designated route from an abstract availability of a core sequence.

Set U_t=Σ_(j<t)(p'_j−p_j) and V_t=Σ_(j<t)(q'_j−q_j). The minimum starting amounts of prefix and suffix padding are separately
```
P_min=max(0, max_t(p_t−U_t)),
Q_min=max(0, max_t(q_t−V_t)).
```
The minimum ambient order is |C_0|+P_min+Q_min. Indeed after the first t gadgets the available padding is initial padding plus (U_t,V_t); meeting the two inequalities at every step is necessary and sufficient. For sufficiency, use the last p_t singleton sites immediately before the core and first q_t immediately after it. Every arc between these sites and farther padding is already forced by SCC order, so one may insert the literal gadget and carry both remainders forward. Since Hamilton paths concatenate across the SCC order, their count is exactly H(C_t); lifting adds no error in the floor or cap.

Both prefix and suffix counters matter even for tiny cores. Start from cyclic triangle a→b→c→a. Absorb the nearest prefix singleton x by reversing x→c. The strong four-core has H=5: its paths are xabc, xbca, abcx, bcxa, cxab. Next reverse a→b, making a the first suffix singleton while the new core is x→b→c→x, with H=3. This transfers one prefix vacancy to a suffix vacancy. Repeating the same two gadgets k times is a decorated route with floor 3, cap 5, and maximum core order four, but it needs k prefix sites initially, hence ambient order k+3. It does not imply that reaching an unmarked triangle from an unmarked triangle needs those vertices; the nontrivial requirement is the prescribed left-in/right-out route.

This refines the distinction in the [floor-dependent birth-barrier projection](https://github.com/eliottcassidy2000/each-problem/commit/a2dbf78e005afe6b143b51fc16ff82653e1be539): a projected graph can certify impossibility of a short route, but a projected path claimed at a prescribed ambient size needs either a literal lift or this two-sided accounting. No shortest-route or unrestricted descent theorem is asserted.