# Both-on feasibility adds an extra cubic pair to a planar crossover lower bound

This strengthens the [first/last-contact bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797967328700529) and [the independent boundary tax proof](https://github.com/eliottcassidy2000/math/commit/45c12e6496add44273e6266922d3c1820f4f4e5c) using the one state not needed there.

Consider a planar subcubic directed acyclic disk gadget, with four alternating boundary terminals, intended crossing weights U>V>0. Assume the heavy-only, light-only, and **both-on** words each have balanced selected-flow lifts, with actual matching terminal bits. Let m=ceil(U/V).

**Claim.** There are at least **4m cubic interior vertices**, rather than 4m−2. This is a cardinality lower bound, not an optimality claim for the exact constant in the available upper constructions.

Fix one heavy-only lift H and one light-only inlet-to-outlet path P. Every edge of P has capacity ≤V because the light flow is acyclic and total V. The standard first-entry/last-exit argument gives at least m distinct inlet sites and m distinct exit sites along P in H, all cubic. The heavy source-to-first-entry prefix network requires ≥m−1 binary branching vertices outside P; the last-exit-to-heavy-sink suffix network requires ≥m−1 binary merging vertices outside P. These sets are disjoint because of cubic degree. Total ≥4m−2.

Suppose equality. Work in the union of the edges used by the three chosen lifts (retaining the four terminal half-edges). This subgraph still has every counted cubic vertex, and no interior vertex of degree one (every edge in the union carries positive current in at least one conserved lift). Thus the number of cubic vertices in this union is even, by the four-terminal degree-sum parity. It suffices to disprove equality 4m−2.

In equality, all cubic vertices belong to the counted sets. Every cubic prefix site has its three incidences in the first-entry prefix network (one input and two outputs); every cubic suffix site has its three incidences in the last-exit suffix network (two inputs and one output). Each of the exactly m P-inlet and m P-exit sites has its two path incidences and its one off-path incidence, oriented respectively into or out of P. There are no other branching sites. Degree-two sites are just serial subdivision vertices of these routes. In the union graph the prefix network cannot receive input from P, since all its off-P attachments at P are entries. Similarly there are no extra P outlets or uncounted branch choices in it. Every heavy-source unit is consequently sent through the m inlet edges. Each of these has capacity at most V: it is the difference of the adjacent H currents along P, both in [0,V]. If even one inlet were unused in any lift with the heavy terminal on, the other m−1 could carry at most (m−1)V<U. Thus **every inlet must be active** in the both-on lift as well.

In the heavy-only lift the first cubic site along P cannot be an exit, since the P inlet carries zero heavy flow and no H current has entered P yet. It is therefore an inlet. In the both-on lift, V units from the light terminal must follow P until that first site: no earlier branch exists. Its incoming off-path heavy edge is also active with positive weight. The outgoing P edge has capacity at most V, and there is no second outgoing edge. Conservation is impossible. This contradiction to the both-on lift rules out equality. Since the union's cubic count is even, the next possible value is 4m. QED.

For the dyadic ratio two case this excludes six-vertex gadgets even if their single-wire lifts are perfect; any full four-word cube needs at least eight cubic vertices. It narrows the finite search against the ten-vertex occupancy-switch upper bound, and identifies the both-active word as the actual missing resource. The argument relies on the named entry/exit arcs, not on a selected count in an unmarked projection.

Archive connections:
- [Golden four-tiling 1,1,1,5 memory](https://github.com/eliottcassidy2000/math/commit/b1341287ef71832e60d9ea5d8efbba74c95ac846) separates the both-active fiber from the single-active fibers.
- [June LRC14 overlap-tax Menger cut](https://github.com/eliottcassidy2000/math/commit/23292844d1b1867456399d340dea170bfdcf9256) retains actual charged contacts.
- [Physical versus pooled prime branching budget](https://github.com/eliottcassidy2000/math/commit/12d9f7473d86291b178bd7e088951bf936276649) distinguishes sharp saturation of a named bank from aggregate slack.
- [Cubic crossing via four-state dual triangulation](https://github.com/eliottcassidy2000/math/commit/bf58eba4abe8bcb27371808ceb079743c4ca640c) supplies an all-four-state upper construction but with more vertices.

This concerns planar weighted balance gadgets and does not establish actual tournament split-table realizability.
