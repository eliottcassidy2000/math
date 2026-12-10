# A low-budget Moore spectral repair must concentrate on a K4

2026-12-10. Under the [spectral repair formulation](slack_seminar_moore57_spectral_repair_155_replacements_20261210.md), suppose an actual Moore-57 bank differs from the eight-symbol template on 56 touched branches and spends at most 161 matching replacements. Then the spectral defect of its reader comparison has **exactly four touched branches and all six blocks nonzero**. This is a necessary reduction for the next budget, not a new universal edit lower bound.

Write C for the comparison on the centered 399-dimensional point reader, H=C²+C−56I for its nonzero spectral defect, M_i for incident edit masses, and x_i=(M_i−8)_+. Every H support edge satisfies x_i+x_j≥14 whenever neither endpoint is the reference, and more precisely M_i+M_j−m_ij≥30. The excess ledger gives L=Σx_i≤34 at R≤161: h≥16 noncheap sites, and L≤4(2R−280−h)/3.

If some M_i≥30, it spends at least 22 and all other sites together spend at most 12. Thus the defect would be a star. Use [Euler's star obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796933776144109): an isolated site would contradict commutation on a leaf column, so the star spans. Decompose by its center as C=[0,U*;U,V], H=[0,h*;h,0], U*U=56I. Commutation gives h=UT for symmetric T and Vh=0. Together with h=VU+U this forces T²=T. If its rank is r, the nonzero defect sector has dimension 2r and adjacency trace zero (paired ±√56); the remaining trace-zero sector with eigenvalues 7 and −8 would require 15|399−2r, impossible for 1≤r≤7.

Hence the reference is isolated in H. The sum of each block column is zero by CH=HC read at the reference, and minimum nonzero degree is two. There cannot be a matching of size three (it costs 42), or a cycle of length ≥5 (it costs at least 35). There can be at most one nontrivial component because two each need a cycle (together at least 42).

## Relative maps on eight rather than 56 labels

For a defect column with exactly two targets i,k the blocks are A and −A. Every outside branch o gives (C_oi−C_ok)A=0. At least
```
57−s_H−floor(M_i/2)−floor(M_k/2)
```
of these outside pairs use two actual Moore tables, where s_H counts the sites touched by H. Their relative permutations send each triple label to distinct slots by no squares. The group they generate fixes every column of A (the reference is among the actual pairs and supplies the identity). Each orbit on triples has size at least the number q of these relative maps.

The relative group is induced by permutations of the eight points. If it admits a fixed vector in the centered point reader, it is intransitive on the points. If q≥22 this is impossible: a split 1+7 leaves an orbit of triples of size at most 21 (choose the singleton and two others), and a stable point subset of size 2,3,4 leaves a triple orbit of size at most 6 (take both plus one, take the triple, or take three of the four). These exhaust intransitive actions, allowing a union of point orbits. In particular if q≥7 the only possible intransitive orbit type is 1+7, with exactly one centered fixed line, spanned by a centered single-point indicator.

If s_H≤5, then q≥52−25=27, since M_i+M_k≤16+L≤50. Thus no degree-two column can occur. A support on at most five sites with minimum degree three must be K4: at five, the complement has maximum degree one and the support contains a five-cycle.

## Larger support has only two hubs, which is impossible

A connected minimum-degree-two graph on at least six sites with no matching of size three and no cycle longer than four must have a two-vertex cover, with every outside vertex joined to both hubs. To see this, first take a four-cycle if there is one. No site can be at distance two from the cycle, since that gives a path on six vertices and a matching of three. No two outside sites can be adjacent (combine their edge with a cycle matching). Hence outside sites have at least two cycle neighbors. For any two outside sites, two distinct chosen neighbors cannot be consecutive on the cycle, or the two remaining cycle vertices would complete a matching of three. Therefore all outside neighborhoods are the same opposite pair, the hubs. The other opposite pair cannot have its diagonal edge, again by a matching of three. If there is no four-cycle, the graph is a cactus whose only cycle blocks are triangles; two cycles cannot share an edge. Three different triangle blocks yield disjoint edges by rooting the block tree and choosing outside the attaching vertex in each nonroot triangle. Two disjoint triangles connected by a bridge also yield a three-matching (use the bridge, avoiding its endpoints within the triangles). Two triangles meeting at a vertex give only five sites; bridges cannot hang off them without another triangle, by minimum degree. These cases prove the assertion.

Here a four-cycle costs at least 28, so h≤21 by the excess ledger, and s_H≤h: a cheap site would need two neighbors with x≥18 because its M is four, spending at least 36. The two-hub comparison thus has q≥57−21−25=11 common outside actual transports. For every leaf, the block A_j from it to the first hub has image on the same fixed line spanned by a unit point-star v, using the same outside group for the hub pair. The block to the second hub is −A_j. The single possible hub-to-hub block is skew by the reference column sums: those sums express it and its transpose as opposite sums of the A_j*. It also has rank at most one, since all A_j have image in the same line. A real skew-symmetric matrix of rank at most one is zero.

Consequently H has rank two. Its image is spanned by the normalized hub vector u=(e_i−e_k)⊗v/√2 and one orthogonal leaf vector. In these coordinates H=[0,α;α,0], α≠0, so the commuting adjacency C on this sector has equal diagonal expectations. Its trace there is
```
2⟨u,Cu⟩ = −2⟨v,C_ik v⟩ ∈ {−2,2/7},
```
since a symbol permutation either fixes the marked point (overlap 1) or moves it (overlap −1/7). But on the remaining 397-dimensional kernel of H the adjacency only has eigenvalues 7 and −8. Its trace must cancel this two-dimensional trace, so the latter is an integer congruent to 8·397=11 modulo 15. Neither possibility qualifies.

The only remaining support is K4. The surviving problem involves three receiving branches per defect column rather than the common fixed space of two relative maps.
