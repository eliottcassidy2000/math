# Median fixed points and exact geodesics of cooperative tournament replacements

2026-12-12. Continue [Shannon's directed dependency graph](https://github.com/eliottcassidy2000/math/commit/4377f4679d28b917c9fd7af7e099bc5e41b8c943) under the same distinct-role and deletion-card hypotheses. Nothing here assumes that all tournament extensions into \(n+k\) have distinct roles.

Contract strongly connected components of the implication graph. A state selects some components, obeys all implications, and never selects both ends of a conflict (a conflict within one component makes it forbidden). The move graph toggles one component per edge. The distance, as in Shannon's result, is Hamming distance on components: remove toward the intersection in implication order, then add toward the target in reverse implication order.

## The exact order of all shortest transformations

For states \(X,Y\), the moves in any shortest path are exactly the removals \(R=X\setminus Y\) and additions \(A=Y\setminus X\), once each. All permissible shortest move words are exactly the **linear extensions** of this precedence graph:

- If \(u\) implies \(v\) and both are removed, remove \(u\) before \(v\).
- If \(u\) implies \(v\) and both are added, add \(v\) before \(u\).
- If \(u\in R,v\in A\) conflict, remove \(u\) before adding \(v\).

Implications between a removed and an added component in either direction contradict one endpoint's validity, so cannot occur. The precedence graph is acyclic: each of its two internal orders is acyclic, and every cross arc points from removal to addition. For necessity, reversing one of the displayed orders creates precisely its forbidden intermediate two-bit state. For sufficiency, any coordinates fixed by both endpoints are compatible with both values taken by any varying bit. On two varying bits all possible violations come from the displayed constraints. This describes all geodesics, including those interleaving removal and addition without passing through the intersection.

## Majority and fixed points

For any three states, coordinatewise majority is a state. If it violated a two-coordinate clause, each value in the forbidden combination would occur in at least two of the three inputs, so some input would violate the clause. Unary bans are preserved too. The unique vertex lying on all three pairwise intervals is this majority: each interval fixes coordinates where its endpoints agree, by the Hamming distance formula. Thus the component move graph is a **median graph**.

More generally let \(\mu\) be any finitely supported probability measure on the states. Assign strict-majority coordinates their majority value. There is no binary clause between a fixed strict-majority value and a tied coordinate that forbids one of the tied values: the two offending values would have marginal frequencies summing to more than one. Likewise no two strict-majority values can be incompatible. On tied coordinates one can therefore copy the tied bits from an arbitrary state, yielding another valid state.

Consequently the set minimizing \(\sum_w\mu(w)d(v,w)\) consists exactly of the states agreeing with all strict-majority bits. It is nonempty and has a canonical nearest-point projection: overwrite those bits and keep the tied bits. The decomposition of Hamming distance shows that this projection lies on the shortest path from the input to every minimizer. In particular the minimizer set is convex and gated. When there are no ties the minimizer is unique.

If a finite group acts by graph automorphisms on the component move graph, the uniform measure of an orbit is invariant, hence its gated median set is invariant. **An odd-size orbit gives a fixed parent copy**, since no bit is tied and the minimizer is unique. An odd-order group always has odd-size orbits. The even-order case genuinely differs: for a two-state component graph the symmetry interchanging its ends has no fixed state. This argument is intrinsic to graph automorphisms, even if the action is not given in labeled coordinates.
