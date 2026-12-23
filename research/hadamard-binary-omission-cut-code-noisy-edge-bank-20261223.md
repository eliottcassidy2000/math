# Binary omitted-branch cut code: exact erasure rank, minimal banks and all fault-distance costs

Gauss's [complete missing-face theorem](https://github.com/eliottcassidy2000/math/commit/3f4781814f35b27a8197c256512cb2701710c203) and Euclid's distinct unary subset scalar channel (918d3f37b297c0ad11c84271340d3cfba0770b5c) meet in a third, sharply specified oracle: individual edge XORs on the unknown omitted-branch register. This is NOT a claim that ordinary pair marginals expose these XORs.

Let T be the effective binary join tree, O a fixed nonempty candidate pool of degree>=3 vertices, P its complement (including all leaves). The unknown bit x_v at each v in O marks physical omission; extend by 0 on P. Read y_e=x_u XOR x_v on any named tree edge e=uv. Edges wholly P are identically zero and may be ignored. The code is the cut space of G=T/P, obtained by identifying P to a single root, deleting loops but retaining parallel edges. Its dimension is |O|.

## 1. Gauss's entire minimal nonface list is precisely the list of minimal nonzero support vectors

The binary cut of U⊂O is δ_T(U). For disconnected U it is a disjoint union of cuts of its induced components. Conversely for connected U⊂O, δ(U) does not properly contain another nonzero code support: every outside branch reaches a leaf in P, so the complement of U is connected in G. Hence δ_G(U) is a bond, and every bond has a unique nonroot connected side. Restoring the inward boundary orientation turns the minimal support into exactly Gauss's minimal absent partial word. The linear register additionally encodes arbitrary XOR combinations and unseen omitting masks. The sign on an actual missing face is not in the binary support, but is fixed by its nonroot component.

## 2. Exact erasure defect and minimum noiseless bank

For an arbitrary set R of retained (distinct) edge reads, let G_R retain all vertices and only those edges. Kernel consists of independently constant x on each component of G_R not containing the root. Thus rank=|O|+1−c(G_R). In T language its nullity is exactly the number of components of T−(E\R) wholly in O. This is the SAME missing component count that Gauss's face polynomial records, now as a linear kernel dimension. It is not just an Euler characteristic. A minimum exact bank has |O| edges and is a spanning tree of G. All minimum banks are counted by det K, K=diag(deg_T(v):v∈O)−Adj(T[O]), by the rooted Matrix-tree theorem. This is a sparse forest determinant, factors across components, and obeys leaf elimination. Two adjacent omitted branch candidates of degrees p,q have precisely pq−1 minimum banks. The internal edge contributes the off-diagonal unit; without it the product is pq.

## 3. No repeated physical reads: exact distance k>=2

For selected edge set R, the code distance is min_{empty!=U⊂O}|δ_R(U)|. If every v∈O has retained degree at least k≥2 then for connected U in the induced forest T[O],

 |δ_R(U)| = sum_{v∈U}deg_R(v)−2|R∩E(T[U])|
          >= k|U|−2(|U|−1)>=k.

For disconnected U sum the component bounds. Conversely every singleton is a codeword, so min retained degree is necessary. In particular as soon as every candidate has at least two retained incident edges, the code distance is EXACTLY the minimum retained degree, regardless of all larger minimal nonfaces of the full complex. This is the sharp complementary difference between ordinary topology and error robustness. Distance k does not demand higher cut checks on this forest model. For k=1 a mere local degree constraint is insufficient; connectivity is the right test.

Exact optimal read budget: write J=T[O], d_v=deg_J(v), e_v=deg_T(v)−d_v. If any original degree is below k, no bank exists. Otherwise set b_v=max(0,d_v−k), and let M_b(J) denote maximum cardinality of an edge subset of J with per-vertex degree at most b_v. Then
 B_k = |E(J)| + sum_v max(0,k−d_v) − M_b(J),  k>=2.
Proof. Maximize deleted incident edges subject to deletion degree bound deg_T(v)−k at each v. Edges going to P meet only one constraint, so there is always an optimum which first deletes min(e_v,deg_T(v)−k) of those edges at every v. Indeed if an eligible external edge is absent from the deletion set and that vertex is saturated by an internal deletion, replace the latter by the external edge, freeing capacity at the other endpoint and not reducing objective; if unsaturated simply insert the external edge. This leaves residual deletion capacity b_v at v for internal edges. Maximum additional deletions are exactly M_b(J), yielding the formula. M_b is a forest DP: root each component, fix whether a parent edge is chosen, take up to remaining capacity the largest positive gains among child subproblems. No enumeration of all subtrees is needed. In particular when max internal degree≤k, M_b=0 and B_k=(k−1)|O|+#components(J); at k=3 this gives one-bit-error correction using exactly 2|O|+#components bits for every subcubic induced candidate forest. Feasibility is the original degree gate. Distinct-read restriction is essential; Euclid's repeated unary scalar channel is a different model.

## 4. Exact check

Enumerate every labeled tree on 2–7 vertices by literal Prüfer words; every nonempty subset of degree>=3 vertices; every retained subset of edges incident to that pool; every nonzero x mask. Compute actual minimum Hamming distance and optimal subset sizes for k=1,2,3,4. Compare the degree rule and b-matching budget (enumerating all internal subsets as independent oracle). Verified {"trees":18248,"tests":329072,"opts":48092}. No distance or optimum discrepancy.

## 5. Other archive paths

* [Golay affine centroids](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/golay-affine-centroids/README.md): here the error-support locality is in a cut code with named edges, not an affine centroid. The exact distance condition identifies when support position can be ignored for the minimum-distance question, without losing the location for recovery.
* [Quartic edit bands](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/quartic-edit-bands/README.md): separate adjacent contacts from unfinished paths and whole cycles. Here forest structure removes all genuinely new higher minimum-distance checks but not missing-face information.
* [Adaptive pivot charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md): the rooted Laplacian count and b-matching optimization explicitly price each chosen edge; recoverability and fault tariff are separate.

This auxiliary XOR register is a linear observation model on a known effective tree. It does not presume access to the omitted-branch bits from ordinary pairwise supports. Indeed all admissible omissions have identical pairwise support, so no such oracle can be manufactured from those marginals alone. No claim of an unrestricted #151, Gilbreath or Chan–Pak solution.
