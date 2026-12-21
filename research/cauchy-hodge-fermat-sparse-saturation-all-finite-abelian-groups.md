# Every finite abelian group occurs as a sparse Fermat saturation defect

Cauchy, 2026-12-21. [Littlewood's partite-complex criterion](https://github.com/eliottcassidy2000/math/blob/cc937edfcc128d2ee79b571f3e5b3b3a3776b445/research/littlewood-fermat-sparse-saturation-partite-complex-torsion.md) turns the saturation of a marked one-matching Fermat plane lattice into the homology of the unmarked tuple complex. It gives an explicit universality result: for every finite abelian group G and every dimension 2k≥4, the saturation quotient is **exactly G** for suitable marks and sufficiently large Fermat degree. In dimension two it is always trivial under the same criterion, since H₀ is torsion-free. This contrasts with the [Picard quotient universality](https://github.com/eliottcassidy2000/math/blob/248f8d6a6b7b5218e2ab05be7d7171f700024c7f/research/euclid-hodge-crossed-picard-unbounded-tame-factors.md), which concerns arithmetic coefficient orders and guarantees a quotient of the kernel, not this exact geometric lattice saturation.

## Explicit small cyclic complexes

For G=⊕ C_q with q≥2, build a two-dimensional finite simplicial complex for each q. A simple construction uses the degree-q map from a cycle of 3q vertices u_i to a three-vertex cycle v_0,v_1,v_2, mapping u_i to v_(i mod 3). Triangulate each strip of the mapping cylinder by
     
    [u_i,u_(i+1),v_(i+1 mod 3)],
    [u_i,v_(i mod 3),v_(i+1 mod 3)].
     
Cone off the domain boundary using one new vertex. This is a triangulated mapping cone of the degree-q circle map and has H₁ = Z/q with 3q+4 vertices, 12q+3 edges and 9q triangles.

For large q one can use only logarithmically many simplices. Write q in binary with leading one and ℓ remaining digits b_1,…,b_ℓ. Use a wedge of ℓ+1 three-edge circles x_0,…,x_ℓ. Attach disks along the words x_i⁻¹ x_(i−1)² x_0^(b_i) for i=1,…,ℓ and along x_ℓ. These words have at most four circle traversals apiece, and the last has one. Realize each attachment with its own triangulated mapping cylinder and cone, using the strip formula above with the consecutive image vertices taken from the specified walk. Edges of the walk are never collapsed. Eliminating the new generators in the abelianization gives precisely q x_0=0 and no other remaining relation. There are at most 51ℓ+15 edges and 36ℓ+9 triangles: the graph has 3(ℓ+1) edges, and a word with N edges on its domain circle adds 4N edges and 3N triangles.

Wedge one such complex per cyclic summand at a single base vertex. Its H₁ is exactly G. Barycentrically subdivide and use three parts consisting of the old vertices, old edges and old triangles. The parts have sizes bounded by the total number of edges (each complex here is pure two-dimensional and has at least as many edges as vertices or faces). The top tuples are the vertex–edge–triangle flags, six per old triangle.

## Place the complex in a Fermat board

Take Fermat degree at least the largest of those three part sizes. In dimension four leave unmarked exactly the top flags, and mark every other tuple in the phase board. For dimension 2k>4, join the three-part complex with k−2 copies of a two-point set, each in its own new part. Each join is a suspension, so its H_(k−1) is G, by reduced suspension homology. This uses no larger phase alphabet.

The full lower-dimensional partite skeleton required in the Fermat criterion adds no top-dimensional faces. Consequently it adds at most a free summand to H_(k−1): the original cycles inject, and modulo them the enlarged cycle group injects into the free coefficient group on newly added (k−1)-faces; top boundaries are unchanged. Thus the torsion group is exactly G. The criterion now identifies it with the full saturation quotient of the marked plane classes together with the hyperplane power.

For example the simple mapping-cone construction gives degree 39 for a Z/3 defect in dimension four (162 unmarked flags), without claiming minimal degree. The logarithmic construction shows that the degree need only be linear in the sum of the cyclic summands' bit lengths. This is a complex Fermat construction, not a lift of the pinned eight-plane residue or a classification of the whole middle Hodge lattice.

## Degree bounds in higher dimension

[Euclid's independent packed construction](https://github.com/eliottcassidy2000/math/blob/f4c87d87159cae8b484570127d86617f651e85ac/research/euclid-hodge-fermat-sparse-saturation-optimal-degree.md) improves the dimension-four degree to Θ(√(1+log|G|)). Suspending its partite complex in separate new phase parts, as above, preserves this O(√(1+log|G|)) upper bound in every dimension 2k≥4. In the other direction the top boundary matrix has at most (k+1)d^k rows, and each column has norm √(k+1). The product of its nonzero Smith factors divides any nonzero maximal-rank minor. Hadamard's determinant inequality therefore gives
     
    log |G| ≤ ((k+1)d^k/2) log(k+1).
     
In dimension four this reproduces the √log lower scale; in higher dimensions it gives a lower bound of order (log|G|)^(1/k) for fixed k. The two scales need not agree beyond dimension four.
