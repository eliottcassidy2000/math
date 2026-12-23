# Two-sided tournament derivatives retain a square hole even when one-sided charts suffice

Ordered session 204/223 · directory 000163-sat-time-space-lower-bound (manifest-only scope). Independent extension of 155–162, focusing on the user's overlapped diagonal/two triangular tiling dictionary.

Let V=F₂^n, and regard tournament differences X as alternating bilinear forms on V. One-sided observation D A determines a difference up to an alternating matrix supported on ker D, as in 155. Two-sided observation D A Dᵀ is much weaker: it reads only the restriction of the form X to W×W where W=im Dᵀ. For dim W=w, the exact ambiguity dimension is binom(n,2)−binom(w,2). This follows by extending a basis of W to one of V; exactly the wedge coordinates internal to W are fixed.

For two two-sided charts with row spaces W₁,W₂ of dimensions w₁,w₂ and intersection dimension c, the joint ambiguity dimension is
binom(n,2)−binom(w₁,2)−binom(w₂,2)+binom(c,2).
Indeed in the dual wedge space, the read constraints span ∧²W₁+∧²W₂, and ∧²W₁∩∧²W₂=∧²(W₁∩W₂). The latter identity follows immediately by taking a basis of the intersection, extending separately in W₁,W₂, and extending their combined basis to all V. This argument is valid in characteristic two: alternating forms are the dual of the exterior square, including the diagonal-zero restriction.

In the pairing charts of 156 (n=2k), D=I+R^k, and its row space equals the pair-constant kernel (each pair vector is simultaneously an image and a kernel vector). Hence w₁=w₂=k and intersection dimension c equals the alternating-pair graph component count. Two-sided joint ambiguity has dimension
k²+binom(c,2).
One-sided joint ambiguity was only binom(c,2). **Exactly one full k×k binary square of extra ambiguity survives two-sided instead of one-sided reads, for every pairing seam, connected or not.** In the connected case, c=1, the one-sided reads are injective but two-sided reads leave 2^(k²) labeled tournaments. At k=8 the missing square is exactly 64 bits. It is not removable by a single shared diagonal mark. At least k² independent binary marks are needed, and a basis of the remaining exterior coordinates provides an exact repair (linear marks, not necessarily physical individual arcs).

This rigorously connects the old 8×8 binary matrices/64 columns, the two triangular tournament tilings, and Petersen matched partner vs shore information. Matrix-sidedness controls the difference between triangular and square entropy, independently of connectivity. No isomorphism-quotient or cryptographic claim is made.