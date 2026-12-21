# The exact linear normalizer of the 5–11–23 receipt action

For the companion-only seed L(5)×L(11)×L(23), L(p)=F_p²⋊(Z/p²)^× with scalar reduction, the third rung has a 30-dimensional binary shear bank. Its linear image is
```
H = GL_5(2) ⊗ ⟨s⟩ on V=F_2^5⊗F_2^6,
```
where s is the transposition of the two AGL_1(11) source coordinates, fixing the remaining four. This note computes the linear normalizer of this image, not the automorphism group of the full third rung (the receipt action has a kernel).

The exact normalizer is GL_5(2)⊗C_GL6(2)(s). Indeed the derived group of H is its perfect GL_5(2) factor. Its F_2-linear span as operators is the full algebra of left matrix multiplications: transvections give off-diagonal units and paired products yield diagonal units. A linear normalizer of this algebra is a product of a left and a right basis change: the induced algebra automorphism is inner by transporting a system of matrix units, and its residual centralizer is the right matrix algebra. Finally the center of H is precisely ⟨1⊗s⟩, so the right basis change must commute with s. Conversely every such change normalizes H.

In a Jordan basis of s−I, with one image vector, four trivial vectors, and one preimage vector, the right group consists exactly of matrices
```
[1  a  b]
[0  C  d]    C ∈ GL_4(2), a a row, d a column, b scalar
[0  0  1]
```
and has order 2^9 |GL_4(2)|. This follows by equating the two products with the rank-one matrix E_(1,6), which forces the first column and last row shown; invertibility of C is the remaining condition. The upper unipotent part is a binary Heisenberg group, with commutator a d′+a′d. Hence the legal cross-coordinate changes are not limited to GL_4 on the four fixed source coordinates.

These right normalizer maps centralize the linear action of the full third-rung complement, so they do extend to actual automorphisms of that group (fixing the complement). They are also all outer unless identity: a conjugator fixing the complement pointwise has trivial image in its center (the two equal affine factors form a centerless wreath factor), so would be a pure receipt, acting trivially on the receipt bank. Thus Out of rung three contains an explicit subgroup of order 2^9|GL_4(2)|. The full first-complete calculation still requires controlling the kernel of the linear action under fourth-rung automorphisms. This separates a verified linear normalizer and actual outer subgroup from a claim of exact tower termination.
