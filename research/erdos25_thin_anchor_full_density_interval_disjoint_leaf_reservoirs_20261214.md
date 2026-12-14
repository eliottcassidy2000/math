# Every density between the thin-anchor extremes is attained

Let F be a fixed nonzero integer polynomial. On a bipartite prime support graph choose one permitted F-root residue class modulo pq for each edge, with arbitrary delays T_(pq)≥pq. Let P be the set of anchor primes, Q the disjoint leaf primes, h_p the number of distinct roots of F modulo p, and assume

- all these primes are good, with at least one root;
- Σ_(p∈P) 1/p<∞;
- for each anchor p, its actual leaf neighborhood Q(p) satisfies Σ_(q∈Q(p))1/q=∞.

The set of possible natural survivor densities is the **entire closed interval**
```
[ ∏_(p∈P)(1−h_p/p),  ∏_(p∈P)(1−1/p) ].
```
This extends the [extremes for the complete bipartite two-root example](https://github.com/eliottcassidy2000/math/blob/cdd32a61e0f5fca2541da4d1a73860b632c89b68/research/erdos25_polynomial_root_harmonic_prime_edit_criterion_20261214.md), including support graphs with very uneven overlapping neighborhoods. It does not address arbitrary support graphs in Erdős #25.

Discarding all but finitely many anchors costs O_F(Σ discarded 1/p) by the [thin-prime edit estimate](https://github.com/eliottcassidy2000/math/blob/cdd32a61e0f5fca2541da4d1a73860b632c89b68/research/erdos25_polynomial_root_harmonic_prime_edit_criterion_20261214.md). What remains is a finite anchor core with singleton outside supports, so the natural density equals the unactivated Haar mass as in that result. This applies to every assignment below.

## Reserve genuinely independent leaf coordinates

For every anchor p and every one of its h_p root labels a, reserve a subset Q_(p,a)⊆Q(p) with divergent reciprocal sum, pairwise disjoint over all marked (p,a). This simultaneous reservation is possible without any Hall inequality: list the countably many marked demands with each recurring infinitely often, and each time allocate a **finite** set of previously unused neighbors of reciprocal mass at least one. At any finite stage the unused reciprocal mass of that anchor is still infinite. This makes the actual coordinates used by distinct light labels disjoint even when the raw neighborhoods coincide.

Fix one heavy label a₀(p) at each anchor. Its designated reservoir will always be assigned to that label. For every other label pick a subset of its reservoir whose exact survival product is a prescribed common number s∈[0,1], using a fixed available leaf-root residue at each q:
```
∏_(q used for this label) (1−1/q) = s .
```
For s=0 use the entire reservoir; for s=1 use none. Any intermediate s is attainable because the positive weights −log(1−1/q) tend to zero and sum to infinity. To get a prescribed finite sum, greedily consume a term whenever it does not overshoot the remaining target. If the limiting remainder were positive, all sufficiently small terms would be consumed, contradicting their divergent sum. Assign every other edge at p to its heavy label. The heavy label remains heavy, including on the reserved heavy reservoir.

The condition for survival at each anchor is now, up to a null set: it is not on any F-root, or it is on a light label and that label's selected leaf restrictions all pass. An occupied heavy label has joint survival probability zero, since one must avoid a named root at a divergent set of independent leaf coordinates. Outside that null event all heavy restrictions are irrelevant. By the disjoint reservoirs, the remaining events for different anchors use disjoint coordinates. Hence the total survivor density of the constructed assignments is
```
D(s) = ∏_(p∈P) [1−h_p/p+(h_p−1)s/p].
```
The product is continuous on [0,1] by uniform convergence of the tail (h_p≤deg F for good p and the anchors are thin). It is nondecreasing and spans the two endpoints, so it realizes every intermediate density.

For any assignment, the event that no anchor is on an F-root has the lower endpoint mass and survives. Conversely at each anchor at least one label has divergent reciprocal neighbor mass, because the neighborhood is the finite union of label classes there. Occupying any such label kills survivor mass by independence over leaves. Avoiding one heavy label at every anchor bounds the survivor mass above by the upper endpoint. These arguments also cover zero endpoint factors or the case h_p=1 throughout, when the interval collapses.

The new ingredient is not summability of the row reciprocals, which can fail. It is reserving disjoint named **leaf coordinates** before assigning labels, so that light-sign restrictions can be mixed continuously while the heavy-sign obstruction remains exact.
