# Crypto-notes traversal 000062 — exact selector flip geometry: complete bipartite local move banks

Session 129. [000062](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000062-lwr-from-lwe) title only. Independent pure graph combinatorics.

## General structural theorem (any n)

Let an edge coloring of K_n with red/blue be given; its monochromatic triangle bank is held fixed. An edge is individually flippable iff its two endpoints have opposite colors to every third vertex. Indeed if the other two edges of a triangle coincide, changing the third toggles monochromatic status; if they differ, it cannot. Let F be the graph of individually flippable edges.

**Every nontrivial connected component of F is a complete bipartite graph, all its edges the same original color.** The ordinary global color complement does not affect F. For two adjacent flippable edges uv,uw, the criterion forces uv=uw and vw opposite, so F is triangle-free and its connected components have constant edge color. On a length-three F path x-y-z-w, endpoint rows are opposite at every external vertex by three applications of the criterion; at y,z they are also opposite by the adjacent-edge relation. Thus xw∈F. Any odd cycle reduces via this shortcut to a triangle, impossible. Any pair at odd graph distance becomes adjacent by repeated shortcuts, so each component is complete bipartite.

**A subset of these original individually flippable edges may be flipped simultaneously iff it is a matching.** If disjoint, any triangle meets at most one flipped edge and each such flip preserves status. If two edges share a vertex, their endpoints are on one shore of F, with their join opposite original color and not flippable. Flipping both turns their triangle monochromatic. This is exact and valid even far from a balanced coloring. Therefore the local number of safe subsets factors as product over components K_(p,q) of sum_r C(p,r)C(q,r)r!. This is a LOCAL moves theorem; differently sequenced flips could in general transport new individual moves, so no global matching claim outside the census below.

## Complete global atlas at the eight-hole boundary of Erdős #151

Use the 38 sharp minimum eight-color banks in [061](https://github.com/eliottcassidy2000/math/commit/3740bc8a36fe68e2311865b64c5f1cb0bdb0f825). Build the graph of its complement-normalized edge selectors, adjacent when changing a single edge preserves all monochromatic types. Each of the 38 banks has the exact number of selectors previously counted; there are altogether **45 connected components** across the 38 representatives. Their size distribution:
1:31, 2:4, 3:4, 4:1, 6:1, 7:2, 49:1, 209:1.

Every one of these components is EXACTLY the graph of matchings of one disjoint union of complete bipartite blocks. In particular one center state exists such that all other states are obtained by flipping a matching from its original flippable graph, and adjacency is adding/removing one matching edge. This goes beyond the general local theorem, but is proved here only for this sharp n=8 class.

There are four disconnected banks (indices in previous 061 atlas): index 9 has 3+3 states, 17 has 7+7, 31 has 1+1+1+1, 38 has 1+1+1. In all four the automorphism group of the absent triangle bank acts transitively on these components (orders 8,16,32,48 respectively). Hence the quotient by relabeling preserving the actual hole bank is connected. Individual unlabeled matching-graph types do not miss a second inaccessible component.

### All nonsingleton component centers

Each row lists index in 061, size and center's individual moves. A repeated size/edge list denotes different selector components. The full representative banks are in the prior commit.

- 2: size 209, center red bitmask 4185720, flippable edges 04, 05, 06, 07, 14, 15, 16, 17, 24, 25, 26, 27, 34, 35, 36, 37.
- 4: size 4, center red bitmask 9353840, flippable edges 15, 26.
- 5: size 49, center red bitmask 135069304, flippable edges 04, 05, 14, 15, 26, 27, 36, 37.
- 7: size 3, center red bitmask 1039736, flippable edges 05, 25.
- 9: size 3, center red bitmask 33979768, flippable edges 25, 26.
- 9: size 3, center red bitmask 33980020, flippable edges 25, 26.
- 10: size 3, center red bitmask 5183992, flippable edges 24, 25.
- 12: size 2, center red bitmask 9345528, flippable edges 24.
- 14: size 2, center red bitmask 13253112, flippable edges 24.
- 17: size 7, center red bitmask 264250262, flippable edges 26, 27, 36, 37.
- 17: size 7, center red bitmask 264250766, flippable edges 26, 27, 36, 37.
- 20: size 2, center red bitmask 259016078, flippable edges 26.
- 24: size 6, center red bitmask 260320398, flippable edges 05, 27, 35.
- 26: size 2, center red bitmask 199371918, flippable edges 35.

For the four disconnected examples their absent banks are
- 9: 012 056 156 234 357 367 457 467; component sizes 3,3.
- 17: 016 017 023 123 456 457 467 567; component sizes 7,7.
- 31: 035 036 124 127 456 457 467 567; component sizes 1,1,1,1.
- 38: 027 036 045 125 134 167 246 357; component sizes 1,1,1.

## Exact enumeration

For each bank, union the edge variables of every required monochromatic triangle by a disjoint-set data structure. Each remaining triangle supplies the NAE (not-all-equal) constraint on its three edge-component variables. Iterate all binary assignments of these variables fixing the component containing edge01 to 0 (global complement normalization). Retain assignments satisfying all NAE triangles. This independently derives exact counts 1 through 209, matching 061. Connect retained masks if one edge changes, followed by normalizing the first edge. BFS components. At each state x, compute F from all individually preserved flips; enumerate every matching in F, compare resulting normalized mask set to the component. The first equality gives the recorded center. Since all differences from center are matchings of at most 4 edges, complement normalization cannot create any extra adjacency between distinct matchings (complement-mediated difference would need 27 flipped edges). Direct one-bit transitions are exactly addition/removal. Finally enumerate all 8! vertex permutations preserving each of the four disconnected banks and apply them to representatives of components; component orbit is full in each. This proves the relabeling statement with actual named bank stabilizers, not cardinality alone.

## Three archival links

- [July flip-rank via balanced max-cut](https://github.com/eliottcassidy2000/math/commit/dfd46d3b51b7af70d5847ddbff7ed47b6af7aec0): the local neutral flip set is precisely bipartite, but its legal simultaneous transformations are matchings rather than an entire cube; no assertion about general tournament flip-rank.
- [March translucent intra-class tiling lines](https://github.com/eliottcassidy2000/math/commit/7255d4da9c9ca5a685beb52844835d0003aea806): literal translucent edges in a different quotient, the fixed monochromatic triangle spectrum; disconnected labeled neutral fibers become connected under hole-automorphism relabeling.
- [March tiling-class perfect matching/self-flip profiles](https://github.com/eliottcassidy2000/math/commit/ad6f04e0c9cd8b2c7d8d5844c79b4ae22b975c6e): the exact disjoint matching product is the local geometric observation budget.

Useful connection with Littlewood/Kaczynski's recent named score and Smith transport: balanced degree alone cannot name the flippable seam; the pair of signed rows does, and the four exceptional disconnected fibers show the need for an explicit relabeling register. This enlarges the structural dictionary for the eight-color Erdős #151 selector subclass, not the unrestricted proof.
