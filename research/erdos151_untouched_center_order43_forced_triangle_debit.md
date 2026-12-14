# One untouched degree-nine center suffices at order 43

**Theorem.** Every graph of order at least 43 and maximum degree nine with an untouched degree-nine vertex has a safe ten-set. Here untouched means it is incident to no edge in zero triangles; safe means containing no ambient maximal clique of size at least two. Other maximum-degree vertices may be touched and the total free-edge count is unrestricted. This improves the [order-44 theorem](https://github.com/eliottcassidy2000/math/commit/21ac6008c7335220c75159946f144d2636a5d1cb), and does not settle order 42, the all-touched case or unrestricted Erdős #151.

It suffices to handle order 43. For an untouched degree-nine center v put S=N(v). Use the [contact-supply screen](https://github.com/eliottcassidy2000/each-problem/commit/11e5f2e89600196c216ab740b380e24746de152b) and the [seven-mate exclusion](https://github.com/eliottcassidy2000/each-problem/commit/9f3e4d2914b423fcdd5ed5d51ebb38a5fedf6998). In a counterexample the link on S is a three-vertex path and three disjoint edges, and there are w=4,5,6 simple parents. In particular the link is triangle-free. The same contact screen gives at least 37−2w outside vertices with exactly two contacts into S (supports); use all of them, not just double-free supports. A support with a simple parent is unique; H, the support graph on simple parents, is triangle-free and K₂,₃-free. If J is the free-edge graph on their simple mates, H⊆J and J is triangle-free. Hereafter identify a simple parent with the label of its mate only when writing graph indices.

## Every supported triangle pays a forced edge even with nonfree contacts

For a triangle of supports on a,b,c with c simple, replace a,b,c by its three support representatives and the simple mate M_c. There are no retained contacts. M_c misses the two representatives through c because its parent contact is free. The three representatives cannot form a triangle: otherwise, for every pair of supports sharing a parent, the edge between their representatives would make both of their contacts to that parent nonfree. All six contacts would then be nonfree. Every representative would be ordinary, which forces each of the three pairs ab,bc,ca to be an edge of the link (otherwise the ordinary visitor alone extends S safely). The link has no such triangle. Thus the four additions do not induce a triangle. Any edge between representatives belongs to an ambient triangle at their shared parent. The only possible maximal edge among the additions is the crossed edge from M_c to the representative of ab. Failure therefore forces that edge to be free.

This extends the [forced support-triangle debit](https://github.com/eliottcassidy2000/math/commit/c3cd790fdf1b653d209543c19328c82ec716b942), which used double-free representatives. It is the extra debit missing from the seven-mate ledger when fewer simple mates are available.

## Exhaust the mixed-row debit

Write h=e(H), x=9−w, and g=e(J). For each nonsimple center a let T_a be its subset of simple support neighbors. Put q=Σ|T_a|. If r represents the number of supports on two nonsimple parents, counted with multiplicity, then h+q+r≥37−2w and q+2r≤7x (each nonsimple site sees v and a link neighbor). Thus q≥max(0, 2(37−2w−h)−7x).

The [open-wedge count](https://github.com/eliottcassidy2000/each-problem/commit/9f3e4d2914b423fcdd5ed5d51ebb38a5fedf6998) requires at least Σ binomial(deg_H,2) crossed representative–mate blockers at simple centers. Indeed a mate edge between its leaves would close a triangle around the forced free edges to its center mate. At a nonsimple center with simple support neighbors T_a, a pair of leaves outside J requires one crossed blocker, as in the standard wedge exchange. A pair in H now requires **both** crossed blockers, applying the preceding triangle argument separately to each simple endpoint. As H⊆J these counts never charge the same wedge twice. Thus the mandatory number of crossed blockers is at least
```
Σ_b binomial(deg_H(b),2)
  + Σ_a [binomial(|T_a|,2) − e(J[T_a]) + 2e(H[T_a])].
```
Different demands here cannot reuse a crossed blocker. Its representative fixes its two parents and its mate fixes the opposite leaf. If the representative has one nonsimple parent, that parent is the only possible center; if both its parents are simple, two possible centers would require a triangle in H. The bill cannot exceed 8w−2g, since each mate already sees its own parent and has ambient degree at most nine.

For fixed J,H let f(t) be the minimum bracketed local charge among t-subsets of the w simple sites. It is nondecreasing because each added pair has nonnegative charge (zero, one or two). Thus allowing the smallest permitted total q minimizes the relaxed mixed-row bill. An integer dynamic program convolves f exactly x times; it makes no additional assumptions about which mixed supports coexist. The [exact replay](../04-computation/erdos151_order43_mixed_wedge_dp.js) enumerates all triangle-free J on w≤6 (using one relabeling per isomorphism class), all K₂,₃-free H⊆J, and the mixed row bills. The maximum available slots minus mandatory bill is:
```
w                  4    5    6
maximum margin    −2   −6  −16
```
All are negative. This closes the remaining order-43 branch.

The mechanism combines the [exact support-pair ledger](https://github.com/eliottcassidy2000/each-problem/commit/11e5f2e89600196c216ab740b380e24746de152b) with a replay of the mixed rows, not an enumeration of forty-three-vertex hosts. It also mirrors the [ordered noisy-query state](https://github.com/eliottcassidy2000/math/commit/a8354139b24c34a350961cd756e331dbec9ef4b7): keeping paired labels reveals an obstruction missed by a scalar marginal count.
