# Folded K₄ distinguishes balanced from frustrated signs at sharp size

[Euler's sharp triangle-free constraint theorem](https://github.com/eliottcassidy2000/math/blob/8452896a38e6a5a0908e6a5d60beb41a4408ed05/research/euler-chan-pak-folded-triangle-free-constraint-graphs.md) charges no antipodal name to three different triangle orbits. A clique can save that name, but doing so forces frustration. For a signed K₄ of folded directed-triangle orbits, each disjoint from its own mirror, the minimum tournament order is:
```
frustrated triangles of signs     0     2     4
minimum tournament order         12    10    10
```
There is a further K₅ separation: its all-frustrated signing fits on **10 vertices**, while its balanced signing cannot be realized by these triangle carriers at *any* tournament order. For comparison the triangle-free K₃,₃ takes 18 by the previous theorem. This is about named folded constraints, not forbidden whole-tournament path counts.

## Why a shared name is a frustrated triangle

As in [the signed-cycle construction](https://github.com/eliottcassidy2000/math/blob/898d0fc4e49e6868a8feb39a5eaa43e1c58326b3/research/chan-pak-folded-xor-cycle-realization-sharp-size.md), a name is one antipodal pair. Suppose three triangles all use that name. To be disjoint at any edge of the constraint triangle, the selected representatives must choose *opposite* vertices from the name. This gives three binary disequalities, so the sum of forced XOR labels is 1 (in any representative gauge). Thus a balanced K₄ cannot reuse a name three times. Its 12 incidences require at least six names, and assigning one name per edge attains six for any signs. No two triangles then share an ambient edge, so orienting them is independent.

Four names cannot realize even three distinct pairwise-constrained triangle orbits: their name triples must be distinct (if two name triples are identical, a disjointness mode forces their signs to agree up to global flip, so they are the same directed-triangle orbit). Three distinct triples in four names share a common name. Choose representatives all on its + vertex. Each other shared name must now have the same chosen sign wherever reused, since the crossed mode must be the available disjointness. The three directed triangles would pass through this one vertex with all three pairs of its other neighbors. Its arcs to those neighbors would have to be pairwise opposite, which is impossible. This gives the five-name lower bound for both frustrated types.

For five names 0,…,4 take name triples
```
012, 013, 014, 234.
```
Use all + representatives, and orient each directed cycle in the displayed cyclic order. The first three requests agree on their shared edge 0→1; all remaining overlaps have just one vertex. This gives all XOR labels 1 and all four triples frustrated. Changing the sign of name 2 in the first triple reverses exactly its constraint with 234, leaving the common directed edge 0→1 and all other prescribed edges coherent. That gives two frustrated triangles. These cover all signings of the respective types up to switching and vertex relabeling: triangle parities determine a switching class (switch all edges at one chosen root to zero), and permutations of the four vertices act as all permutations of the four triangles labeled by the omitted vertex. The sum of the four triangle parities is zero, so there are no other types.

## K₅ and the contrast with the bipartite graph

A balanced K₅ similarly forbids any name appearing in three carriers. A directed triangle has only three names, and a name reused exactly twice can supply only one of its four incident K₅ constraints. Impossible.

For all-frustrated K₅, use the regular directed tournament on Z/5, with i→j when j−i∈{1,2}. Its five directed triangles furnish the five selected cycles; reflect them in a disjoint antipodal copy and choose the cross arcs orbit by orbit. Any pair of triples in five names intersects. Take all representatives on the same sheet, so every pair forces XOR 1. The five triangles exist because the regular tournament has ten triples and exactly Σ binom(outdegree,2)=5 transitive triples. At most four names would have at most four distinct name triples, so five is sharp. The resulting ten-vertex chart is realizable in a centered Paley tournament over all sufficiently large primes 3 mod 4 by [the marked embedding theorem](https://github.com/eliottcassidy2000/math/blob/07ae4d4831e6a9ff6aa2b47c9a16be830c788cb8/research/chan-pak-antipodal-paley-mod-eight-and-small-spectrum.md).

Archive transfers: [Paley XOR packings](https://github.com/eliottcassidy2000/math/blob/d0ffbc791fac1bf2a9fcd7c999f9f0c59cce5611/research/chan-pak-folded-odd-cycle-xor-packing-and-mod-sixteen.md) distinguish pair modes and cycle consistency; [the fixed-overlap mod-eight read](https://github.com/eliottcassidy2000/math/blob/477146ede732dfc725f3bfbd9218f016edbd27e9/research/euler-tournament-mirror-overlap-hamilton-mod-eight.md) shows why whole supports matter; the [marked atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) motivates treating the same name across three overlaps as a separate datum. No claim about general Hamiltonian count realization follows.
