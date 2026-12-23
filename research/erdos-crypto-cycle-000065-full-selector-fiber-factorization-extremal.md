# Crypto-notes traversal 000065 — full selector fiber factorization and extremal reconstruction for n>=10

Session 132. [000065](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000065-pke-from-planted-xor) title only. Independent pure graph combinatorics.

## Main theorem

For n>=10, every nonempty monochromatic triangle-bank fiber, *modulo global red/blue complement*, has an exact decomposition
`(product of matching graphs of complete bipartite blocks) × {0,1}^b`.
Here the cube coordinates are b **vertex-disjoint discordant four-cycle blocks**, disjoint also from every flippable matching component. They are real obstructions to local flips, not just a multiplicity factor. The single-edge neutral flip graph has exactly 2^b connected components, each isomorphic to the matching graph product. In particular the FULL fiber size is
`2^b ∏_i Σ_r C(p_i,r)C(q_i,r)r!`,
where Σ_i(p_i+q_i)+4b<=n.

Thus the largest full fiber (not merely one component) is exactly
`Σ_r C(floor(n/2),r)C(ceil(n/2),r)r!`.
Unique extremal bank up to relabeling is the two balanced monochromatic clique shores, for n>=10.

## Proof

Use [063](https://github.com/eliottcassidy2000/math/commit/ee4d0153384a763ba152193eb99353103aeab0ab), the general matching-component theorem, and [064](https://github.com/eliottcassidy2000/math/commit/f936d159e58922c0e989c6b9a82b8a04253bed20), the path/even-cycle neutral/relabel compiler based on the published [Pouzet–Si Kaddour–Trotignon reconstruction classification](https://arxiv.org/pdf/1309.1835), Theorem 1.2. At n>=10, the difference between any two same-bank colorings is, up to global complement, a union of even cycles and paths (no Paley9 exception). Call this the sparse difference. It is unique because both a graph and complement cannot have maximum degree <=2 at n>=6.

Choose G maximizing individual flippability in one neutral component, with bipartite flippable graph F. A discordant four-cycle in G means its four edges alternate color, its diagonals have opposite colors, and every external vertex sees alternating colors around the four-cycle. Its induced colored graph is a red P4 (and blue complementary P4). Swapping one opposite vertex pair flips exactly those four cycle edges, preserves the bank, and is a named relabeling. Such a block has no individually flippable edge touching it: an internal edge fails by discordant diagonals or the same external row (n>4); an external edge from a cycle vertex fails because that vertex sees its two cycle neighbors in opposite colors, but the outside vertex sees them in the SAME color.

**Distinct discordant blocks cannot intersect.** Suppose two such cycles are E1,E2. Their individual swaps give G1,G2, both maximum-flippability centers in their respective components, since they are relabelings of G. Their difference E1△E2 has <=8 edges, so at n>=10 it must itself be sparse (its complement cannot have maximum degree<=2); every vertex degree<=2. At any common vertex the two cycles must therefore share an incident edge.
- Intersection one vertex impossible. Intersection two requires one shared edge; then the symmetric difference is C6. By the 064 long-cycle neutral transport, the two new centers are in the same component. But 063 proves two maximum centers differ only by a matching of isolated F edges, never by C6. Contradiction.
- Intersection three requires the two cycles share a whole two-edge path (otherwise some common vertex has degree4 in the symmetric difference). Its end vertices are opposite in each cycle. The fourth vertex of the second cycle is outside the first, so sees those end vertices equally by the first cycle's external condition; but its two cycle edges to them must alternate. Contradiction.
- Intersection four: induced coloring is P4 with complementary P4 and has just one alternating C4 with discordant diagonals (the two disjoint red end-edges must be used). Hence cycles were identical.

All b swaps are vertex-disjoint, commute, preserve G's named F (the blocks have no incidence in F), and preserve bank. From each swapped center the entire matching component is therefore obtained by flipping a matching of the same F. Different cube choices cannot lie in the same component: compare their centers, whose difference has whole four-cycles, not a matching of isolated edges. Complements likewise cannot identify distinct constructed masks, whose pairwise difference has degree<=2.

**Exhaustion:** take any other coloring G' in the bank and choose its sparse difference U from G modulo complement. Every discordant C4 component of U satisfies the external alternating condition by the published pair criterion (triangles with exactly one changed edge); hence it is one of the b disjoint blocks in G. Perform exactly those swaps. The remaining paths, long even cycles and concordant C4s are neutral-transportable as in 064. The resulting center is a relabeling of G and has the same F, so 063 places G' in its matching component. This proves the exact decomposition.

**Maximum:** reserve each of b four-blocks as a separate K2,2, contributing 7 partial matchings instead of 2; together with F, embed all bipartite pieces into one complete bipartite graph, place spare vertices as needed, balance the two shores. Matching count only increases (strictly upon inserting any new edge because singleton matchings added). Thus b>0 cannot maximize, and equality requires one full balanced K_(floor n/2,ceil n/2) on all vertices. At its center the cross edges have one color and all same-shore edges the opposite, giving precisely the two clique triangle banks. This proves uniqueness of the extremal bank and full-fiber maximum. For example 1546,4051,13327 for n10,11,12.

## Exact checks and constructive product examples

Independent NAE enumeration of actual full fibers: for each n=10,11,12, 33 examples (30 random, three explicit structured colorings) all matched the predicted full factorization. In addition construct b=1 or2 four-blocks with red P4 internally and external color depending on opposite-pair bit (vertices 0,3 share bit0, 1,2 share bit1). Between blocks use XOR of local bits; remaining vertices form balanced two-shore red cliques with blue crossings and alternating colors to each P4 block. Independent full NAE counts:
- n=10, b=1: 68 normalized selectors.
- n=10, b=2: 8 normalized selectors.
- n=11, b=1: 146 normalized selectors.
- n=11, b=2: 12 normalized selectors.
- n=12, b=1: 418 normalized selectors.
- n=12, b=2: 28 normalized selectors.
These are respectively 2^b times the balanced partial-matching count on n−4b vertices. Exact enumeration unions edge components required equal by monochromatic triangles, uses NAE on the rest, propagates a clause with two equally assigned bits by forcing opposite on its last bit, and branches on one unassigned component. One bit fixed for global complement. These checks support, but are not needed for, the proof.

## Three archival threads

- [A5 five-cycle split by switching-invariant four-cycle](https://github.com/eliottcassidy2000/math/commit/3c0fba0f68d60dd2e3aa6cb8f927608b63f4f9c9): the discordant C4 is a literal invariant of the inaccessible matching component, and its relabel resolves a genuine switch.
- [Exclusive high four-cycles around Moore switch dimers](https://github.com/eliottcassidy2000/math/commit/8372520c00e77dc48a24eafd4d9b7ca1882621fd): exclusivity here is proved by the sparse difference and maximum-center geometry, giving an exact independent binary product.
- [Four-cycle locality at every fixed distance](https://github.com/eliottcassidy2000/math/commit/f608de18cc389febe8a3d77bd422e42f729f25b4): the new all-fiber factorization separates local matching transport from the four-cycle permutation clock.

For Erdős #151 this is a sharp bound on ambiguity of a uniform color-pair selector when the full monochromatic palette is known. It does not ensure selector existence for a general graph. Exceptional Paley masks n<=9 require different treatment, and the previously enumerated sharp n8 atlas remains valid.
