# Cycle 82/223 — heavy-edge nested prime core in Erdős #151

The verified local-step model in [note 000015](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000015-processor-model/README.md) motivates the purely graph-theoretic question of the exact smaller object behind an exposed edge. Use the [#151 conjecture](https://conjectures.io/problems/erdos151-erdos-151) and [safe-seed expansion](https://github.com/eliottcassidy2000/math/commit/0a7643b518fd87be24482233e0d664d6b6ff6d91). Suppose a smallest counterexample has H(n)=10. Then n=R(3,10) in {40,41}, beta=9, degrees<=9. Known Ramsey inputs from [DS1](https://www.combinatorics.org/ojs/index.php/eljc/article/view/DS1), [Angeltveit](https://arxiv.org/abs/2401.00392), [McKay–Zhang](https://users.cecs.anu.edu.au/~bdm/papers/McKayRamsey_R38.pdf).

## Sharp page cap
For any edge uv let c=|N(u) intersect N(v)| be its number of triangle pages. If c>0, {u,v} is safe, since the edge extends to a triangle. The complementary core U=V\(N(u) union N(v)) has n-d(u)-d(v)+c vertices (both u,v already lie in the union). Joining their safe pair to a safe set of U proves beta(U)<=7. Minimality plus R(3,8)=28 forces |U|<=27. Thus
[
c\le d(u)+d(v)-n+27.
]
In particular EVERY edge has at most five pages at n40 and four pages at n41, even if K4/K5 are present. A maximum-page edge must have both endpoints degree9 and its complementary core has EXACTLY 27 vertices. A one-below-cap edge with degree9 endpoints has a 26-vertex core; with degree sum17 it has a 27-vertex core. This is a necessary restriction on physical sharing, not a coloring assumption.

## Nested sharp 26/27-core classification

Suppose any safe pair leaves a core U of order u=26 or 27. Then beta(U)=7 exactly, because H(26)=H(27)=7 and minimality holds on smaller graphs; furthermore every proper induced subgraph of U satisfies #151.

1. Every vertex neighborhood in U is safe, so max degree<=7; applying singleton seed expansion within U to its nonneighbors yields min degree >=u-R(3,7)=3 or4.
2. No K5: four vertices of any K5 would be a safe seed, each has <=3 outside neighbors (degree<=7), giving external union <=13 including the omitted clique vertex. But safe-seed expansion relative to beta(U)=7 gives union >=u-4-R(3,4)+1=u-12, which is 14 or15. Contradiction. Thus clique number<=4.
3. No proper module with an edge, and U is connected: by [module pruning](https://github.com/eliottcassidy2000/math/commit/5be1522e4293643c256b7f742a362b2cb248bfbf) or direct component additivity, any nontrivial such decomposition gives beta(U)>=H(s)+H(u-s). Directly from the exact Ramsey values R1..R8=1,3,6,9,14,18,23,28, minimum of that sum over 1<=s<u is 8 for BOTH u=26,27. This uses smaller induced graphs, not #151 for arbitrary n.
4. For an independent module of t>=2 vertices, degree is common and <=7. Its external neighborhood bound gives u<=R(3,8-t)+t+6. At t=2 this is 18+2+6=26; at t>=3 it only decreases by the Ramsey gap at least2. Therefore U27 has NO independent nontrivial module and is prime. U26 can have independent twin modules only of size two, each with degree exactly 7 (its external union must reach u-2-R(3,6)+1=7). Complete multipartite quotients would give beta>=ceil(u/2)>7, so U26 is an independent two-clone blowup of a prime quotient, with a distinguished degree-7 clone condition.

Consequently **every maximum-page edge hides a PRIME 27-vertex induced core, beta7, degrees4..7, omega<=4**. Every K5 in G must intersect the closed neighborhood of every edge whose complementary core has size26 or27, since U has no K5. This links the [edge-disjoint K5 port catalogue](https://github.com/eliottcassidy2000/math/commit/41d7c0d4d195041250987f24a00b78720e5b7576) to actual nested cores.

## Link to the earlier selector program
At n41 the page cap four is unconditional. If G is K4-free, the prior [mixed-page slack theorem](https://github.com/eliottcassidy2000/math/blob/main/research/erdos151-ternary-fourth-leg-budget-and-mixed-page-slack.md) says a counterexample must contain an all-heavy triangle (all pages>=3) using a four-page edge. It therefore has a prime 27-core behind that edge; all three triangle vertices have degree>=8, and at most one has degree8 (each edge has c>=3, forcing degree sum>=17). At n40 either some five-page edge exists (prime 27-core), or cap four holds so in the K4-free case the same prior theorem forces a four-page edge in an all-heavy triangle; it leaves a 26/27-core. So in the K4-free branch any smallest k10 counterexample must contain one of these exact nested objects. This is a concrete next target for finite selector or structural information, not a claimed closure.

Arithmetic check: all 25 nontrivial splits of 26 and 26 splits of 27 satisfy H(s)+H(u-s)>=8. The minimum occurs, e.g., at s=1 for both. Every assertion above is a direct inequality or previously proved lemma.

## Historical and peer roots
- [October prime cycle-index census and singleton-plus-strong-core distance](https://github.com/eliottcassidy2000/math/commit/235333940cab42a6b4ef7126a742c7cf040e91b0): a specific local edge now forces a nested prime core rather than a coarse degree label.
- [March oriented beta2 twin/missing-edge mechanism](https://github.com/eliottcassidy2000/math/commit/19088de80f70bbaefec6966e5b9f2108ee32a229): the new core law forces no twins at27, but permits exactly degree-7 twins at26. This is a different invariant from homology, not a transferred conclusion.
- [Lattice propagation and 7/21/Res27 pinch](https://github.com/eliottcassidy2000/math/commit/dbd4fd0589224fbceda36a6777c894a790b256c0): the size-specific effect is now a exact Ramsey width wall rather than spectral coincidence.
- Peer [intrinsic odd-carousel prime quotient](https://github.com/eliottcassidy2000/math/commit/9594c2d3a9d041771471ce6100196787567cc366) shows why primality is meaningful under deletion/substitution; here primality at27 is an unconditional necessary condition in the hypothetical counterexample.

#151 remains open. These are necessary nested-core restrictions, not a claim that the cores cannot occur.
