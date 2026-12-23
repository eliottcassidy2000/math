# Quantum cycle-state entropy is an exact double-nerve Betti count

Circular pass 58, directory 000220. Source intro concerns genuinely quantum entropy inequalities. This is an independent exact entropy gluing law for coherent linear-flow states, not a new inequality for all quantum states.

Let G have vertex set of size N and edge set E. Orient edges arbitrarily just to define the signed incidence over F_q. Let L=ker incidence be its cycle space, β=|E|−N+c(G). A compatible affine score/flow fiber is a translate of L. Classical X is uniform on that fiber. For any edge subset A,
```
H(A)/log₂q = dim projection_A L = |A|+c(G)−c(G−A).
```
The kernel of projection is the cycle space of G−A; subtract its dimension. All fibers of the linear map have equal size, proving the entropy.

For disjoint A,B,C put H=G−C and D=E\(A∪B∪C). Contract every connected component of the spanning subgraph on D to a vertex, leaving red A and blue B edges, producing K. Form a bipartite multigraph J with vertices the red connected components of K on one shore and the blue components on the other; EACH vertex of K contributes one edge joining its corresponding red and blue components. Then
```
I_classical(A;B|C)/log₂q = β_1(J).
```
Proof: substituting the projection formula gives c(H)−c(H−A)−c(H−B)+c(H−A−B). After contraction, this is c(K)−c(K_B)−c(K_A)+|V(K)|. The incidence multigraph J has exactly those components/vertices/edges, so this equals |E(J)|−|V(J)|+c(J). Thus exact conditional independence occurs iff J is a forest, counting parallel edges as cycles of length two. The actual component ownership is the full obstruction, not only the number of measured edges.

**Coherent quantum lift.** Let ψ=|L|^-1/2 sum_(x∈L)|x⟩ on |E| q-dimensional local systems. An affine shift is a product of local basis permutations and does not affect the following. For a bipartition A,A^c, quotient L by the direct sum of its subspaces supported on A and on A^c. Each coset gives a product of uniform superpositions on the corresponding two projections, and distinct cosets give orthogonal bases on BOTH sides: equality of a projected coset implies the difference lies in the direct sum. This is a Schmidt decomposition with equal coefficients. Hence
```
S_ψ(A) = H(A)+H(A^c)−H(E).
```
In terms of graph counts this is log₂q [N+c(G)−c(G−A)−c(G−A^c)].

Now for disjoint A,B,C with complement D substitute this formula into quantum conditional mutual information:
```
I_ψ(A;B|C) = I_classical(A;B|C) + I_classical(A;B|D)
           = log₂q [β_1(J_C)+β_1(J_D)].
```
The first nerve J_C is the incidence multigraph built above after conditioning on C; the second exchanges C,D. Therefore a coherent cycle state has exact quantum conditional independence iff BOTH physical incidence nerves are forests. One classical forest criterion alone is insufficient. The corresponding weak-monotonicity slack S(A|B)+S(A|C) is the same double-nerve count for I(A;D|B), by purity.

Example a single cycle with A,B nonempty proper separated edge subsets, C empty, and any D nonempty: classically every edge is the same cycle amplitude up to sign, I(A;B|C)=log₂q and I(A;B|D)=0. If D also empty both terms equal log₂q, giving the 2log₂q GHZ/Bell bipartite mutual-information budget. This shows how one underlying cycle can be read twice or only once depending on which named outside seam is retained.

Archive: carry odds entropy and equivariant labels (retain actual named register), anonymous partition moment law (coarse equality classes need their own reconstruction), acyclic-fold chambers and long-cycle gluing (one missing direction can reappear across a boundary). Gauss's local quantum entropy comparison-graph bound used a degree-three seam; here a precise two-nerve criterion gives the entire conditional information on the restricted graph-flow state. No claim for arbitrary quantum states or the full source inequality.
