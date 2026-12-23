# Fundamental group and complete carousel-substitution homology

Ordered cycle 49/223 · directory 000008, pinned source manifest a9d52cd52f439085d5bcb306a8c318cd258878e9, manifest only. Independent pure topology. Strengthens peer tetrahedral relations f6974704674260f2f94399a3959d3514ba36c296 and our rank-one carousel classification 9594c2d3a9d041771471ce6100196787567cc366. The peer composite-carousel Betti decoder (4f59187358e1e1337189b76f8907f36245edba95) uses homogeneous layers; the following allows unrelated children, even torsion in their higher homology.

## 1. Nonabelian classification

The fundamental group of the transitive-subtournament complex of ANY nonempty tournament is either trivial or infinite cyclic. It is infinite cyclic exactly for substitution into an odd regular carousel as classified in 9594c2d3a9d041771471ce6100196787567cc366.

Proof: collapse the spanning star at an arbitrary vertex v. The fundamental group of the complete 1-skeleton is free on the remaining edges, equivalently on root-triangle loops. Transitive root triangles kill their generators. Orient the remaining (cyclic) loops by v→x→y→v for x in the out-shore and y in the in-shore. A transitive triangle not meeting v has at most two of these surviving edge generators, since their support is bipartite. With two there is one exponent +1 and one -1 (the shared source or sink), so the nonabelian relation is just identification of generators. With one the generator is killed. With zero the relation is vacuous. No longer relator occurs; higher-dimensional simplices add no relations to π1. Hence π1 is the free group on unmarked connected components of the root's bipartite graph. The forbidden induced 2K2 proof in 4d0be08ed3b4897759f6f2fd97ee4b07754e91e0 gives at most one component. This shows there is no hidden perfect π1 after the integral H1 is lost, specifically for this complex (not general path or metagraph homology).

## 2. Integral higher homology: arbitrary nonempty substituted children

Let q=2k+1, C_q the circular tournament where i beats its next k vertices, and L_i=X(T_i) the transitive-subtournament complex of any nonempty child. Let K=X(C_q). For each cyclic interval I of length r, let J_I be the iterated simplicial join of L_i for i∈I. Then the full reduced integral homology of X=X(C_q[T_i]) is

H̃_d(X;Z) ≅ H̃_d(S¹;Z)
 ⊕ (⊕_{I cyclic, |I|=k} H̃_{d−1}(J_I;Z))
 ⊕ (⊕_{I cyclic, |I|=k+1} H̃_d(J_I;Z)).

Every interval is counted by its starting vertex, once. This is a homology decomposition over Z, including any Tor contributions already carried by the integral join groups. We do not claim a wedge homotopy decomposition or a result about the universal cover.

In particular over any field define B_i(t)=Σ_{d≥0} dim H̃_d(L_i)t^{d+1}. Then

B_X(t)=t² + t Σ_(|I|=k) ∏_{i∈I}B_i(t) + Σ_(|I|=k+1)∏_{i∈I}B_i(t).

Degree here is cardinality (homological degree +1); it avoids hidden suspension conventions in recursive applications. Since every child is connected, every B_i has valuation at least 2. Thus there is NO higher reduced homology in degrees 2,...,2k−1. At exact degree 2k the rank is the number of length-k cyclic intervals all of whose children have rank-one H1. The term from length k+1 intervals starts at degree 2k+1. If every child has H1=Z, the first higher nonzero group is exactly Z^q at degree 2k, giving a homological reading of the outer carousel size. If all children are transitive, their complexes are contractible and only H1 remains.

## 3. Proof at the chain level

For any finite simplicial K and nonempty finite complexes L_i, a simplex in the substitution consists of a face σ of K and a nonempty simplex in each L_i with i∈σ. Choose a named vertex p_i of L_i. In augmented simplicial chains, graded by face cardinality, split each child as the two-generator subcomplex (empty face, p_i), with differential p_i→empty face, plus its reduced chain summand W_i: in cardinality one take augmentation-zero chains, in cardinality≥2 take all chains. The split is integral and respected by the differential.

Tensor the splits in the substitution chain complex, retaining exactly the supports that are faces of K. Decompose by the set σ of factors using W_i. These factors never disappear under the differential. All remaining factors are named p_j or empty, and their allowable supports are the faces of link_K(σ). Thus the augmented chain complex splits as the direct sum over σ∈K of the graded tensor of augmented chains of link_K(σ) and the W_i for i∈σ (the Koszul signs are the usual ordered-factor signs, changed by only a signed reordering if σ factors are collected). For σ=∅ this is the original K. For nonempty σ, this is exactly the reduced join complex with the reduced chains W_i shifted by face cardinality. This proves the desired homology formula once the links of K are known, without appealing to a field or to a homotopy splitting.

A set of vertices of C_q is transitive iff it lies in one circular interval of k+1 vertices: its unique source beats all others, so all lie among its next k successors; conversely such an interval is totally ordered. K is homotopy equivalent to the circle: take the q closed arcs [i,i+k] in R/qZ. Their union is the circle and every nonempty finite intersection is a connected arc or point because each arc is shorter than a semicircle. The nerve has the same interval-face description as K (a family of starting points lies in a backward arc of length k iff its arcs meet). The finite good-cover nerve lemma applies, e.g. by triangulating at all endpoints and using the subcomplex version.

For nonempty face σ its minimal clockwise containing interval [s,t] has span d≤k, uniquely determined by its source and sink (for singleton take d=0). Every maximal interval containing σ is obtained by extending left/right by total h=k−d vertices. If there is a missing vertex inside [s,t], it is in every facet of the link, making the link a cone. Otherwise σ is precisely the consecutive interval. For h=0 the link is the empty-face complex S^{-1}; for h=1 it is two isolated extension points S⁰. For h≥2 its h+1 facets are the sets of j nearest left and h−j nearest right vertices, j=0,...,h. Their intersections are nonempty precisely for index sets not containing both extremes 0 and h. The nerve is two simplices with contractible nonempty common face (h≥2), so the link is contractible. Exactly the length k and k+1 cyclic intervals therefore contribute in the augmented splitting. This completes the proof.

## 4. Independent finite checks

Direct enumeration of the simplicial faces of substituted tournaments and F2 boundary elimination on all singleton-or-C3 child choices at q=3 and5 (8+32 cases), and 20 choices at q=7 (bit masks (53j+127) mod128, j=0,...,19). 60 cases and 69,248 enumerated faces including empty faces. Face sets were generated by taking every one of q consecutive windows and all transitive subsets in each child, then deduplicating. Boundary matrices were generated by single vertex deletion and column elimination over F2. The exact predicted Betti vectors matched all cases, including all-C3 choices:
q=3: β1=1, β2=β3=3;
q=5: β1=1, β4=β5=5;
q=7: β1=1, β6=β7=7.
All other reduced ranks vanish for these examples.

## 5. Archive transfer, not conflation

* March 15 S90e near-transitive portal/Möbius β1 (61e2b97fdf6070ce0987efcefa9ad745787237b5): the present complete classification is for the simplicial transitive complex, not every GLMY path-homology convention. It specifies when the loop is literally a nonabelian fundamental-group generator.
* March 22 S178 full tournaplex external vs internal homology (0f700a8e2aefd4bf9444da70d3e55f953a43789c): here a decomposition by marked child supports retains internal chains while isolating the external circle.
* Riesel Prym integral deck three-torsion overlap (cb604a6491c3dcf3dfaf3965f3a65eb83cb443ad): preserving integral chain summands matters because dimension/field Betti reads alone discard torsion. The chain splitting above preserves such torsion if present in joins; it does not assert Riesel minimality or a Prym correspondence.

The abstract-structures marked-register cross-topic index distinguishes attaching words from their homology maps. This theorem settles π1 for one explicitly specified tournament complex while leaving arbitrary higher torsion and Chan–Pak open.
