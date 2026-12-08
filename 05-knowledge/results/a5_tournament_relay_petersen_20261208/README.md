# Tournament relay for three marked-pair observers

This is a physical 30-vertex tournament construction for the [three-route A5 test](https://github.com/eliottcassidy2000/math/blob/becc56dda6c2e543441858b173b3237593ee28c3/05-knowledge/results/quintic_marked_pair_bypass_20261208/README.md). It is not an unmarked Hamiltonian count construction or a solution of the generic quintic.

## Relay theorem

A card is two disjoint pairs on five labels; it swaps both and fixes the bypass label. More generally give each observer r a permutation p_r of the five labels. Use five input vertices I_r(x) and five output vertices O_r(x). Within observer r put I_r(x)→O_r(y) exactly when y=p_r(x). Between distinct observers r,s put O_r(x)→I_s(y) exactly when x=y. Reverse the edge on all other input/output pairs. Comparisons of two inputs or two outputs can be completed arbitrarily (the replay uses transitive completion on each kind). This defines exactly one arrow on every pair even when both route orders r,s and s,r will be used, because the wires use different pairs of vertices.

For a named cyclic itinerary of distinct observers, count routes touching one input and one output from each observer, in that order. From each initial address the whole route is forced. It closes iff the composite permutation fixes that address. Dropping the closure test gives the full input/output permutation, not just a scalar. This is an exact operation on marked directed cycles; unmarked cycles of the ambient tournament, and its Hamilton paths on all vertices, count other things. No extra data beyond the labeled ports and itinerary are used.

Here are two actual 30-vertex boards (the table describes the four indicated marked cycle readings):

| Cards | AB | AC | BC | ABC | Group generated |
|---|---:|---:|---:|---:|---|
| `23:45; 14:35; 15:24` | 0 | 0 | 0 | 1 | Dihedral, order 10 |
| `23:45; 14:35; 13:24` | 0 | 0 | 0 | 0 | A5, order 60 |

In the first board the unique closing route has successive addresses 5→4→4→1→1→5, then closes with the equal-address wire back to the first input. In the second board no three-observer route closes. If AB is a five-cycle then C remains in the same dihedral group iff the three-observer return is an involution, equivalently has exactly one fixed address. In the all-pairs-order-five chamber the only two triple outcomes are order two or five; the replay obtains 60 and 20 triples respectively. The two-observer zero readings agree throughout that chamber. This is ordinal “who handed which address to whom,” not an inference from the pairwise marginals.

A5 cannot be a group of genuine automorphisms of any finite tournament: an involution would swap some vertex pair, reversing its unique arrow. Thus the transport action is essential, not a decorative replacement for an ordinary symmetry. For a given quintic these permutations must be sourced from the actual root monodromy or Galois group before the test says anything about solvability.

## Petersen is the un-oriented address book

The ten unordered pairs of the five labels are vertices of KG(5,2), the Petersen graph. Edges are disjoint pairs: precisely the fifteen cards. Color a card by its omitted label. A vertex has degree three because its complement has three labels; each of those labels uniquely specifies which other pair to use. Thus **three visible choices at a pair, five global bypass labels**. The five labels can be recovered from the uncolored graph as its maximum independent sets: a pairwise intersecting family of at least four 2-subsets must have a common element, since a triangle of pairwise intersecting 2-subsets cannot be extended.

Every Petersen pentagon reads all five bypass colors once. A label appearing at k of its vertices is covered by 2k incident cycle edges (its occurrences cannot be adjacent); it is the bypass on the other 5−2k edges. Since k≤2, each label is bypassed at least once. With five edges, all five colors therefore occur once. The replay finds twelve such pentagons. The diameter-two Moore budget is 1+3+6=10 here: disjoint pairs are adjacent, and intersecting pairs have exactly one common neighbor (the complement of their union). This derives the budget directly from the relay's pair addresses, without using the classification of Moore graphs.

## The precise 3-to-5 and the analogy

A card involution on the five labels has orbit sizes 1+2+2. The three orbit objects are one stationary address and two pairs, exchanging the two directions locally when their members are marked; lifting gives five with the stationary one still alone. In the [older tiling/Platonic comparison](https://github.com/eliottcassidy2000/math/commit/aef43264516c2c3d7f9fb0e3b863d9a9051ae191), Platonic duality also has one stationary tetrahedron and two exchanged pairs of solids. The flat regular tilings instead have one stationary square tiling and one exchanged triangle/hexagon pair. These are orbit statements, not a dimension-raising map. A Berggren node's parent and three outgoing branches provide a useful prospective routing syntax, but a ternary Pythagorean tree does not by itself select the label-preserving identifications that close a Petersen pentagon. The alternating input/output wiring above is the explicit closing rule that a bare branching count lacks.

Run `node replay.js` to verify the tournament comparisons, the 455 triple receipts, and the Petersen pentagons.
