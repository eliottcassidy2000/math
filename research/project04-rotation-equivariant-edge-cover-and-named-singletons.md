# Rotation-equivariant Newton probes without singleton reads

Let g>h≥5 be odd, and require invariance under a subgroup of rotations of order L dividing g. Write q=g/L. In the unrestricted pair-only model the exact feasible report counts and native ranks are

    L divides R,  (hg+L)/2 ≤ R ≤ g(g−1)/2;
    native rank = 2dR.

Thus removing singletons costs exactly L native blocks at the minimal invariant inventory, but no extra addresses. This couples the [edge-cover construction](https://github.com/eliottcassidy2000/math/blob/864a78547e19d959493d0fa6dd1fce9e1548bd2f/research/project04-pair-only-newton-edge-covers.md) to the [rotation-equivariant frontier](https://github.com/eliottcassidy2000/math/blob/96cf5392590548dd1baaa645df54c9db2286dd2b/research/project04-odd-newton-rotation-equivariant-exact-frontier.md).

## With an allowed graph and specified singleton names

Keep the short-offset cycle-power backbone B. Choose the singleton names as a union of subgroup orbits. On the q name-orbits, form the quotient graph H of allowed extra pair orbits, **retaining loops**. Let U be the name-orbits not receiving a singleton. If some name-orbit in U has no incident allowed edge or loop, no completion works. Otherwise the exact minimum number of added *pair reports* is

    L ( |U| − ν(H[U] with loops removed) ).

An interorbit edge lifts to a perfect matching of two name-orbits. A loop lifts to a nonempty constant-degree graph on its name-orbit, of degree two: there is no order-two rotation in the subgroup. Both types cover all names in their incident orbits. Every pair orbit has size L. The quotient therefore asks for an edge cover of U that permits loops and attachment to optional vertices. To attain the formula, match inside U as much as possible and cover each unmatched member by one incident edge or loop. For the lower bound, an inclusion-minimal cover decomposes on U into disjoint internal stars and singly covered vertices: edges between two doubly covered vertices can be deleted; loops and edges to optional vertices only contribute singly covered vertices. Taking one edge from each internal star gives a matching whose size equals the saving over |U|.

Native sufficiency uses the same proper-support and triangle tests as the backbone proof. Each name has one extra appearance, so one-name changes are detected. The complement of a one-name support has an internal triangle if its core cut alone gives only h−1. All other proper cuts already give at least h+1. Under full support, either the backbone triangles suffice, or use total inventory at least (hg+1)/2 and at most floor(g²/4) canceling pairs. This works even when matching pairs are replaced by an arbitrary edge cover.

## Sharp unrestricted range

The near-antipodal offset (g−1)/2 gives a cycle on the q name-orbits when q≥3; choose a minimum edge cover of size (q+1)/2. At q=1 the offset gives a loop and its full orbit covers every name. Thus one obtains (hg+L)/2 reports. No other bank can do better: single-name incidence forces 2R≥hg, and report orbits force L|R. Adding unused pair orbits realizes every subsequent admissible count. At 21 names and distance 5, a 7-fold rotation gives 56 addresses at rank 112d without singletons, or 56 at rank 105d allowing them.

This is why the quotient graph cannot be used unchanged from the matching proof: an internal pair orbit cannot be selected by an invariant matching, but *can* furnish an invariant edge cover. In a source comparison, an orbit supported at a single quotient name need not behave as a rank-one read. This is a finite orbit-counting result, not a claim about a global Frobenius transport.
