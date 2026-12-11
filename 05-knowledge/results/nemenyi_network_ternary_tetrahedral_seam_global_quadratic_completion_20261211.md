# A global quadratic completion decides whether a tetrahedral seam network keeps nine

[Euler’s two-piece seam calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797024652055179) says that the common restricted quadratic form, not just the seam dimension, decides the factor of nine. For a network of ternary tetrahedra, even agreement on *every* seam can fail to preserve nine. The missing condition is a single global symmetric form on the linear quotient of the marked directions. This gives a full finite Smith recipe for arbitrary networks in the exact-label model.

## Setup and criterion

At each vertex i of a finite graph take the ternary local comparison ring R_i. It has additive group Z/9 + V_i, where V_i=F₃³ in logarithmic coordinates and its multiplication on V_i is L_v L_w=3B_i(v,w) for a nondegenerate symmetric form B_i. For example, in the reference-port basis B_i=I+J. The logarithm of a marked translation g_v is L_v=(g_v−1)−(g_v−1)²/2. These logs add, are killed by 3, and recover g_v=1+L_v+L_v²/2. This uses the local comparison ring relations, in particular that products of three augmentation factors vanish. The presentation therefore keeps the actual translation, not just its reduction modulo 3.

An edge identifies a common finite-dimensional F₃ space S with marked linear embeddings into the two incident V_i. Form the network ring R by imposing these identifications on the marked translations in the ordinary tensor product of the local rings. This is the [exact-outside-label tensor model](https://github.com/eliottcassidy2000/math/commit/c68df8125bd0316c07e35374877139b074410029), not the Cartesian product of independent lossy reads. Let W be the quotient of ⊕V_i by all the linear identifications, and let j_i:V_i→W be the canonical maps.

**The factor of nine survives if and only if there exists a symmetric bilinear form C on W such that C(j_i v,j_i w)=B_i(v,w) for every i,v,w.** Thus one can decide it by row reduction of a linear system over F₃, with one unknown per symmetric coordinate pair of W. In particular, no local V_i can collapse any nonzero vector into zero in W if nine is to survive.

To prove necessity, note that the image of each logarithm in R has order dividing 3. Logarithms are identified exactly when the translations are identified; dividing by 2 is legitimate at these powers of 3, and the logarithm and exponential are inverse polynomial formulas for the individual marked translations. Thus the images define a linear map from W to the subgroup of R killed by 3. If 3·1 survives, choose an F₃-linear functional on that subgroup taking 3·1 to 1. Composing the product of two log images with this functional gives the required C.

Conversely, equip Z/9 + W with the ring structure determined by scalar action mod 3 on W and product uv=3C(u,v). It is associative because all triple products from W vanish. Each local ring maps there via j_i, preserves the marked translations by the logarithm formula, and sends 3·1 to a nonzero element. They factor through R, so nine survives.

## The entire list from a finite algebra

Let D be the F₃ dimension of

    Sym(W) / ( (j_i v)(j_i w) : i a piece, v,w ∈ V_i ).

This is the mod-3 comparison ring, since each V_i is square-zero mod 3 and the edge identifications become linear. It can be computed degree by degree, stopping above the number of pieces: every monomial there repeats a piece after expanding into the generating local marks. The ordinary tensor product already has only one order-nine summand (all factors except its all-scalar tensor are killed by 3). Its quotient therefore has at most one such summand. The full Smith group is consequently

    Z/9 + (Z/3)^(D−1)    if the bilinear completion exists,
    (Z/3)^D              otherwise.

This recipe accounts for arbitrary seam ranks and cycles, including degenerate restrictions.

## The obstruction can occur without collapsing any marked direction

Use three pieces and identify coordinate planes 12 on edge (1,2), 23 on edge (2,3), and 13 on edge (3,1), matching the corresponding axes. Then W is itself a three-space and every j_i is an isomorphism. Choose ordered bases in the local reference-port coordinates as follows:

    piece 1: e₁, e₂, e₃
    piece 2: e₁, e₂, e₁−e₃
    piece 3: e₁, −e₁+e₂, e₃.

For B_i=I+J in the original coordinates, these bases all have diagonal Gram entries 2. Their off-diagonal triples (12,13,23) are respectively (1,1,1), (1,1,0), (2,1,0). The three matched planes pass their local tests. But after all gluing, the first and third chart require different values on the same pair of global directions (1,2). There is no global completion and no factor of nine. Since j_i(V_i)=W, the mod-3 ring is the scalar plus a square-zero three-space, so the exact group is (Z/3)^4. This obstruction is not the collapse mechanism of the signed line cycle.

## A signed cycle and a many-piece shared seam

Take three pieces in a cycle, one common marked line in each piece, and identify the generators by +1,+1,−1 around the cycle. All paired restrictions agree since either sign preserves the norm. But W identifies a generator with its negative, killing it, so no global completion exists. The remaining two directions per piece have zero internal products mod 3 and commute across pieces, giving D=3³=27; the group is (Z/3)^27. With all signs positive the common line survives and a form does extend. The shared line annihilates all log generators mod 3, while the other directions contribute dimension 3³ by tensoring. This gives D=28 and group Z/9 + (Z/3)^27. Both cycles pass every isolated edge test; the difference is the return sign.

More generally, if r pieces all identify the same abstract k-dimensional seam with no additional identifications, nine survives exactly when all the pulled-back forms on the seam agree. Choose private complements, use the common restricted form and the within-piece prescribed pairings, and assign arbitrary cross pairings between private complements of different pieces. Mod 3 the shared seam annihilates all log generators and there are 3−k private generators per piece with internal square zero. Therefore

    D = k + (4−k)^r.

The two-piece law is recovered at r=2. A tree of possibly different seams also preserves nine whenever each edge restriction agrees, by adjoining leaf pieces one at a time and extending the current bilinear form over the shared subspace. These are finite marked gluing statements, not a definition of arithmetic or absolute shtuka.

Hooks into older work: [refresh spectra versus laziness](https://github.com/eliottcassidy2000/math/commit/c959eb4a197fdc9bfc19c8a59d03f84fd131675c) separate identical local reads from their compositions, the [odd-partition magnetic clock](https://github.com/eliottcassidy2000/math/commit/b0caf82735ee1d1e5da44f2d928e860bc3294c88) suggests retaining a cycle return sign, and the [tetrahedron boundary signs](https://github.com/eliottcassidy2000/math/commit/a37e12900dcaeba4eac535ebbacece491f8d1c7c) motivate checking the marked seam rather than just its size.
