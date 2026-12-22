# Signed ternary complete boards: score compression and sparse zero-defect NP-completeness

Complement the [parity-gauge mincut theorem](https://github.com/eliottcassidy2000/math/commit/797bca2d143a0e577f48253047131a97fc4ff2e6) and [joint stride gluing](https://github.com/eliottcassidy2000/math/commit/a4c994a75a792f93899744268f7d04a310c6eb55). The following is a different exact algorithm for dense frustrated reports, and a hardness boundary for their zero marks.

Label every unordered pair of N vertices by 0 (desired equal bits) or orient it (desired ordered bits 0,1). All mismatches have cost one. Let Z be the zero graph, D the directed other marks, s_v=outdeg_D(v)-indeg_D(v). For S the zero-valued vertices put k=|S|, z(S)=|delta_Z S|. Mismatch count is |E(D)|-U(S), with U=e_D(S,V-S)-z(S). Exactly
2U(S)=k(N-k)+sum_(v in S)s_v-3z(S).
Proof: 2e_D(S,V-S)=|delta_D S|+sum_S s_v, and the directed cut size is k(N-k)-z(S). Thus score compression is exact, provided the zero graph is named.

If Z is empty (an arbitrary tournament), sort outdegrees descending d_1,...,d_N. At k the optimum is sum_(i<=k)d_i-binomial(k,2), so the increments d_k-(k-1) strictly decrease; read the optimum at one score-index crossing (two adjacent cardinalities in a tie). This works even for maximally parity-unbalanced complete nonzero boards. If Z is a union of disjoint cliques, each size-m clique with r chosen vertices contributes zero-cut r(m-r); choose its r largest scores and optimize the resulting local tariffs by ordinary knapsack over all block counts. Bounded-treewidth zero graphs also admit bag DP with the bag bits and total chosen count. If a specified small vertex set deletes all cross-defects of a clique partition, enumerate its bits and alter the residual unary scores before the same DP.

## NP-completeness with only vertex-disjoint zero squares between cliques

Unrestricted unit-cost complete board repair is NP-complete even when the directed complement is Euler-balanced at every vertex and Z consists of equal-size cliques plus *vertex-disjoint* K_(2,2) cross graphs (cross-defect degree at most two). Use [Garey–Johnson–Stockmeyer's Simple Max Cut](https://doi.org/10.1016/0304-3975(76)90059-1).

Given an n-vertex Max Cut instance G, add n isolated vertices and complement to make H on 2n vertices. Its minimum bisection is n²-maxcut(G), since every cut of G can be padded to a balanced cut. For each vertex v of H make one zero clique B_v of common even size m, with m>6 Delta(H)+1 and m²>12|E(H)|. For each H-edge uv, add four zero cross pairs, forming K_(2,2) on two designated vertices in each B_u,B_v. Use disjoint designated vertices per incident edge, possible since m>=2 Delta(H). All remaining pairs are nonzero. Every zero degree is m-1 or m+1 (odd); the overall order N=2nm is even, so the nonzero complement has even degrees. Orient its Euler circuits. Then s_v=0 for every vertex.

Let r_v be the chosen size in B_v, R=sum r_v, and C count crossing inter-block zero edges. Twice the reward is
F=R(N-R)-3 sum_v r_v(m-r_v)-3C.
Fix all blocks but one with 0<r<m. The first two terms as a function of r have coefficient +2r². The weighted interpolation of the two monochromatic endpoint values at r exceeds the actual partial value by 2r(m-r)>=2(m-1), whereas the last term can change by at most 12 deg_H(v). Our m makes the improvement strict; at least one endpoint improves the objective. EVERY optimum is therefore block-monochromatic. If K blocks are selected, F=m²K(2n-K)-12|delta_H S_blocks|. Any balanced K=n beats any unbalanced K because m²>12|E(H)|. The optimum is exactly m²n²-12 minbisection(H)=m²n²-12n²+12 maxcut(G). Polynomial-size reduction, no weights or repeated marks, and membership in NP is immediate.

This locates an exact algorithmic boundary: parity frustration alone does not make a report hard. Complete oriented marks compress to scores. Named zero marks are the remaining carrier, and even sparse disjoint cross-squares between otherwise trivial zero cliques can encode hard bisection. Coherent arithmetic stride reports remain in the balanced-gauge class: no hardness claim about them or about pi digit recognition.

## Three archive splices
- [Strong metagraph score cuts](https://github.com/eliottcassidy2000/math/commit/a2341d5df7fe2c2a117faa26b32db56ab8c744b6) read minimum directed cuts from sorted scores; the opposite extreme is the score/index crossing.
- [July staircase map-graph cut/cycle split](https://github.com/eliottcassidy2000/math/commit/f8b5054061a30ecf1292a13b7133dbb025dd0dc6) uses incidence at named clique ports; here the separate cross-squares preserve the hard couplings.
- [Convex packed-cardinality height sweep](https://github.com/eliottcassidy2000/math/commit/0c9b2c46fa4bb64c85af93a3c11ce4898f77f3f6) exploits ordered convex prefix costs; here a negative cardinality term with sparse named cross couplings forces bisection, explaining why that convexity cannot be discarded.
