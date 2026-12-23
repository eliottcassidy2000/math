# 000083 — The first arity-four fractional-only averaging completion: K4 prism and exact order-two obstruction

Source: [000083](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000083-merkle-optimal-ideal-cipher), opening quadratic-vs-quartic gap motif only. This is independent finite averaging, hypergraph resolution and integral gluing, not cryptography.

Previous [000082](https://github.com/eliottcassidy2000/math/commit/29694840fc37b0e4643c3edfa5901887e83ea078) showed for ternary optimal averaging on 27 sites that fractional uniform resolution of the contracted second-layer hypergraph forces actual resolution. For binary on 8, the analogous implication holds because any exact cover's complement is an exact cover. We now give an explicit fractional-only example for arity4 on 64 sites and infinitely many arities b≡4 mod8.

## Prism construction

Let F=K4 □ K2, two disjoint K4 shores joined by four corresponding spokes, a connected nonbipartite 4-regular graph on eight vertices and16 edges. Its perfect matchings are exactly:
* zero spokes: choose one of the three matchings in each K4, 9 total;
* two spokes: choose the two spoke positions, forced remaining internal edges, 6 total;
* all four spokes: one.

There are16 perfect matchings. Every internal edge belongs to three zero-spoke matchings and one two-spoke matching; every spoke belongs to three two-spoke matchings and the all-spoke matching. Thus every edge is contained in exactly4 perfect matchings.

Construct a 4-uniform 4-regular hypergraph H on 16 atoms indexed by these perfect matchings; its 16 hyperedges are indexed by edges e of F, with support the four matchings containing e. Two atoms/hyperedges are not to be conflated: exact covers select hyperedge labels, and their support is a partition of the perfect-matching atoms.

Two distinct edges of F occur together in a perfect matching iff disjoint. Necessity obvious. Sufficiency: two internal edges on the same shore can be completed with a matching on the other; two internal edges on opposite shores can each be complemented internally; two disjoint spokes extend with all spokes; a spoke at i and an internal edge at a,b unequal to i can be joined by the remaining spoke at c and the complementary internal edge on the other shore. Hence two hyperedges of H are disjoint precisely when their underlying F edges meet.

An exact cover of H thus consists of four distinct pairwise-intersecting F edges. In a simple graph a pairwise-intersecting family of four distinct edges must be a star (a nonstar pairwise-intersecting family is at most the three edges of a triangle). As F has degree4, the **eight exact covers are precisely its eight vertex stars**.

## Exact integral obstruction and physical completion
For any z≥1, resolving z copies of H into exact covers amounts to choosing nonnegative integer multiplicities m_v for the eight vertex stars, with 
```
m_u+m_v=z    for every edge uv of F.
```
Because F is connected and contains an odd cycle, the only rational solution is m_v=z/2 at every vertex. Thus resolution exists iff z even, and when it exists the cover multiset is unique. This is the exact order-two integral gluing obstruction of the unsigned incidence star matrix, not a real-rank obstruction.

For optimal arity4 averaging on n=4³=64 named sites, fix the first layer as 16 four-site blocks (atoms). The second layer uses the H supports: each atom has four tokens and lies in four hyperedges, so they may be bijectively assigned to those occurrences. Each H edge then yields a support copied four times. Physical third-layer completion needs a resolution of 4H, which exists (take every star twice). But H itself has NO integral resolution. Thus the ternary fractional-to-integral theorem fails at the first next arity, although the actual physical averaging schedule is perfectly feasible. This is not a locally legal-but-unextendible example; it exhibits the distinction between rational resource and integral unreplicated geometry.

The star multiplicities are forced. For fixed labeled M2 realizing H, the number of named third partitions is (4!)^16/(2!)^8: each hyperedge has 4 distinguishable output tokens, assign to star occurrences independently; permuting the two copies of each star removes 2! per star. Exact counts from the edge/matching control:
{"edges":[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3],[4,5],[4,6],[4,7],[5,6],[5,7],[6,7],[0,4],[1,5],[2,6],[3,7]],"perfectMatchings":[[0,5,6,11],[0,5,7,10],[0,5,8,9],[0,6,14,15],[1,4,6,11],[1,4,7,10],[1,4,8,9],[1,7,13,15],[2,3,6,11],[2,3,7,10],[2,3,8,9],[2,8,13,14],[3,9,12,15],[4,10,12,14],[5,11,12,13],[12,13,14,15]],"degrees":[4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4],"distinct":16,"covers":[[0,1,2,12],[0,3,4,13],[1,3,5,14],[2,4,5,15],[6,7,8,12],[6,9,10,13],[7,9,11,14],[8,10,11,15]],"stars":[[0,1,2,12],[0,3,4,13],[1,3,5,14],[2,4,5,15],[6,7,8,12],[6,9,10,13],[7,9,11,14],[8,10,11,15]],"layer3":"47330370277129322496","M2layer3":"573481971345962705912491117335544747524096"}
All 16 H support sets distinct (directly from the enumerated matchings), so (4!)^16 named second partitions realize this particular labeled H for fixed M1. The product with the third count counts only this specified carrier, not all optimal n64 schedules.

## Infinite arities b=4t, t odd

Take t disjoint lanes. In each lane clone every atom of H t times and replace every hyperedge by the union of all t clones of its four atoms, with t labeled identical copies of each enlarged hyperedge. This produces a b-uniform b-regular multihypergraph on 16t²=b² atoms, with b² labeled edges.

Any exact cover decomposes lane by lane into one of the original stars (choosing a label copy for each edge there). In an unreplicated integral resolution, each original edge in a fixed lane must be used t times; thus star multiplicities still solve m_u+m_v=t, impossible for odd t. In the physical third layer there are b copies of every enlarged hyperedge, so each original edge in each lane now requires bt=4t² uses. Every star can occur 2t² times; combine the choices independently across all lanes into b² exact covers. Assign labeled edge copies arbitrarily. This gives an actual optimal b³-site averaging schedule with no unreplicated resolution for every b≡4 mod8. The construction is parity-specific, not a claim about all arities.

## Connections and scope
* [Fermat half-edge quotient](https://github.com/eliottcassidy2000/math/commit/0134a5f70c9c8b55e5262c023cfa6818b114bd16) (Hadamard): connected unbalanced sign-star network has an order-two defect. Here the exact-cover arithmetic m_u+m_v=z has the identical named odd-cycle obstruction.
* [Rooted tetrahedron local gluing versus full span](https://github.com/eliottcassidy2000/math/commit/81a1a3ffbb2fce912fc8ad4d9a623f5d111545e6): one missing prime direction distinguishes physical completion from unreplicated integrality.
* [Petersen 30-edge trinity](https://github.com/eliottcassidy2000/math/commit/a7e12909dcd970f0080bc68d85ed3a9392148472): from the degree-three/triple resolution to a degree-four prism; its two K4 shores supply a literal tetrahedral counterpart.
* Peer [Stern n8 layered averaging](https://app.slack.com/archives/C0CR5PHT4LR/p1798008012307449) and [Fermat's binary even-cycle theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1798008082737669): base2,3 collapse to integral; base4 fails with a precisely identified shared-star obstruction.

Session118/223. Pure finite combinatorics; no cryptographic guarantee and no open-conjecture proof.
