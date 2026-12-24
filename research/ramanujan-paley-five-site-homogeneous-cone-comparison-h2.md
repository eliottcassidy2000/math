# Five-site homogeneous tests suffice for integral tournament H2

2026-12-24. Improve [the six-site homogeneous cone theorem](https://github.com/eliottcassidy2000/each-problem/commit/ea7e0273e286cbf7236cddca8f4ad0d9dc3a5f3b). The key is to compare two separately chosen cones over a cyclic triangle instead of requiring one vertex homogeneous to the tetrahedron and both old cone points at once.

**Theorem.** If every subset of at most five vertices of a tournament has a homogeneous exterior vertex (uniform source or sink to that subset), then the simplicial transitive-face complex has integral H2=0. Using the cited [mediator comparison](https://github.com/eliottcassidy2000/each-problem/commit/f239e7993d09f5e635b5cc6d7d6a766a69de2712), integral path H2 also vanishes in both regular and distinct conventions. For Paley tournaments this applies for field order N≥156 with N≡3 mod4, improving the previous bound 1296.

## Cone comparison

Fix a cyclic oriented triangle T with oriented edge-cycle boundary ∂T. For any homogeneous exterior point p, p*∂T is a 2-chain of transitive faces with boundary ∂T. Suppose p,q are both homogeneous to T. They need not be compatible with each other: if p dominates T, T dominates q, and q→p, the four-point faces containing p,q and an edge of T can be cyclic. This is precisely the seam where a naive two-cone prism fails.

If p≠q, pick z homogeneous to the five-site set T∪{p,q}. Then z is homogeneous to T and each of p,q. Every simplex of the join [p,z]*∂T is transitive: p is uniform to the two vertices of each edge, and z is uniform to all the other vertices. Likewise [q,z]*∂T is a transitive simplicial 3-chain. The oriented boundary identity is

    ∂([p,z]*∂T) = (z-p)*∂T.

Consequently p*∂T and q*∂T differ by an integral boundary in the transitive complex. The argument uses two separate homogeneous comparisons to the same z, not homogeneity between p and q. If p=q no comparison is needed.

## Fill each mapped tetrahedron

Use the earlier identity on transitive triangles and fixed arbitrary cone choice p_T on cyclic triangles, defining f on the full simplex through degree two. For any four-site tetrahedron σ pick a common homogeneous exterior q to its four vertices. Replace each old cyclic face cone p_T*∂T by q*∂T, applying the preceding comparison separately to each face. The differences are boundaries, with the orienting signs of ∂σ. The resulting mapped boundary is exactly filled by coning it to q: the cone of every transitive triangle of σ is transitive, and the cone of q*∂T vanishes as a repeated-q chain. Equivalently the cone identity ∂(q*c)=c for the resulting 2-cycle c holds in the transitive complex, with degenerate terms zero. Add the individual comparison 3-chains to this fill. This defines f on each oriented tetrahedron, commutes with all boundary maps, and fixes every transitive 2-face. Any 2-cycle of the transitive complex therefore bounds after first filling in the full simplex and applying f. All coefficients and signs are integral.

## Paley field threshold

For five distinct a_i, expand sum_x [Π(1+χ(x−a_i))+Π(1−χ(x−a_i))], where χ is the quadratic character. Nonroots contribute 32 exactly when homogeneous. Roots can contribute only at a source or sink of the five-site induced tournament, at most two, each at most 16. Even subset sizes 2 and 4 contribute respectively ten and five terms. The even-degree character bound in [the six-site proof](https://github.com/eliottcassidy2000/each-problem/commit/ea7e0273e286cbf7236cddca8f4ad0d9dc3a5f3b) is −1−(d−2)√N (smooth projective hyperelliptic curve, monic squarefree polynomial). Thus

    homogeneous exterior count >= (N−31−10√N)/16.

This is strictly positive for N≥156, since 156−31>10√156 (square 15625>15600), and increasing thereafter. Smaller sets extend to five. The fifth site is only a bridge for the two competing cone points; no six-site common witness is needed. Four-site tests alone remain unresolved by this argument: they do not automatically give a simultaneous homogeneous point for T,p,q, and opposite cone directions can be genuinely incompatible.

Archive lenses: [Paley cyclic constraints](https://github.com/eliottcassidy2000/math/commit/7b74ae785c7911bdd8317af02ec1312a586a64a1), [Hasse topology](https://github.com/eliottcassidy2000/math/blob/06baf344cbc2de14e9af24fc895bc69c86621211/research/littlewood-paley-first-topological-defect-hasse.md), and [module contraction](https://github.com/eliottcassidy2000/math/blob/10f14831b966aacfe46248fcd66e9e2772cd2bb9/research/hardy-crypto-note-039-transitive-face-h1-classification.md). The marked seam is a local chain homotopy, not an equality of cone choices. This is an infinite Paley range and a sufficient general-tournament test, not universal beta2 vanishing.
