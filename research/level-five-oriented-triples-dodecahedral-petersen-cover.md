# The other level-five cells have named tournament-side addresses

The [cusp/regular-tournament dictionary](https://github.com/eliottcassidy2000/math/blob/f5abf34d9ed31437c6f4de640eb16e6fad2294c2/research/level-five-cusps-tournament-mirrors-and-ferrers-hull-coefficients.md) accounts for the twelve faces. The same 60-dart map has a direct address for its 20 vertices and 30 edges, using the five named sites and no numerical matching of unrelated census tables.

Fix an orientation of the five-element label set. A vertex is a cyclically oriented triple (a,b,c), where rotation preserves it and reversal changes it. For each of its three possible initial labels a, order the remaining two labels d,e so that (a,b,c,d,e) agrees with the fixed orientation. Connect (a,b,c) to (a,d,e). This rule is symmetric because exchanging the ordered pairs (b,c) and (d,e) is an even permutation. It is cubic and A5-equivariant. Forgetting cyclic orientation sends (a,b,c) to its complementary duad. The two adjacent triples meet precisely in a, so their complementary duads are disjoint and define a Petersen edge. Each of the three neighbors in the Petersen graph has exactly one lift at a given oriented vertex by the orientation rule. Thus this is a literal two-sheet cover of Petersen; reversal of the cyclic triple is the deck involution. The orientation is an auxiliary cyclic order, not the assertion that an arbitrary tournament restricts to a directed triangle on the triple.

To identify the embedded map, mark the initial label a at a vertex. The resulting 60 darts are in bijection with the even arrangements (a,b,c,d,e), because the ordered complement is forced. Right multiplication by r=(0 1 2) in position coordinates cycles the three darts at one vertex. Right multiplication by s=(1 3)(2 4) reverses a dart and takes its vertex to a neighbor. Their product is a 5-cycle. They generate A5: the order of the generated group is divisible by 2,3,5, hence is 30 or 60, and simplicity excludes index two. Thus the map is connected. Its rotations have cycle counts 20 vertices, 30 edges, 12 faces; its Euler characteristic is 20−30+12=2. It is the spherical dodecahedral map with the usual orientation. The corresponding level-five modular quotient has the same map from the order-two and order-three generators; in its 60-dart presentation the truncated Euler characteristic is 20−30=−10, and capping twelve faces brings it back to 2. This is the level-five −1/12 calculation with its actual cells retained.

The five labels therefore give a reversible atlas:

| cell | number | named record |
| --- | ---: | --- |
| dart | 60 | even ordering of the five labels |
| vertex | 20 | cyclically oriented triple |
| edge | 30 | unordered pair of oriented Petersen duads |
| face | 12 | level-five cusp, or one conjugacy class of named 5-cycle regular boards |

Each dodecahedral edge identifies the two darts (a,b,c,d,e) and (a,d,e,b,c), which preserve the internal orientations of the two duads. The two lift edges over the same Petersen edge differ by reversal of both internal orders. The global orientation selects the two permitted combinations of internal orders without choosing a preferred shore.

In particular the two 12s in “12 ordinary tournaments” and “12 modular faces” have different action, while the named face, vertex, edge and dart tables above are all parts of one map. Nothing in this identification turns the other seven self-converse tournament classes into cusps.
