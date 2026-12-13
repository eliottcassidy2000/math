# The blind dyadic shapes are exactly a Newton-polytope erosion

The [rectangular chart](https://github.com/eliottcassidy2000/math/commit/f41c9ca0c3d2ee05071a26d7749bd80fd96b159c) and [per-block area chart](https://github.com/eliottcassidy2000/math/commit/b8234a6c6c7833cf1f7c1864d6ca425fe0d61c41) are two sections of a single rule. Allow only shapes (2^i,2^j) with (i,j) in a bounded convex set C in the nonnegative quadrant. Retain both width histograms and a bank of primitive placements (m_r,n_r). The collision generator is F=(2X−1)(2Y−1)∏(X^{n_r}−Y^{m_r}), by the [collision ideal](https://github.com/eliottcassidy2000/math/commit/07a43af5188a80326efd9037cf1126b0a9ab036e). Write Z for its Newton polytope: the sum of the two unit axis segments and all segments joining (n_r,0) to (0,m_r).

The exact blind dimension is the number of nonnegative lattice points in C⊖Z={q:q+Z⊆C}. Indeed P=FQ and Newt(P)=Newt(F)+Newt(Q). For each direction the extremal monomial slices multiply nontrivially, since the coefficient ring is a domain. This proves the identity by support functions, and convexity of C then makes the erosion condition equivalent to the allowed support of P. In particular, unknown cancellations among interior terms do not shrink the required budget. The quotient monomials at the erosion points form a basis. Translate these points by the lexicographically first monomial of F (ascending degree); querying those cells is an exact triangular repair, requiring as many shape reads as the dimension. Fewer cannot guarantee recovery even adaptively under unrestricted multiplicity, by the positive-baseline kernel argument in the rectangular note.

For example, cap the exponents separately at U,V and also cap their sum at B. Let N=1+Σn_r, M=1+Σm_r, d=2+Σmax(m_r,n_r). Erosion leaves exactly i≤U−N, j≤V−M, i+j≤B−d. If U−N or V−M is negative, there are no misses. Otherwise the dimension, setting A=U−N, J=V−M, L=B−d, is
[
T(L)-T(L-A-1)-T(L-J-1)+T(L-A-J-2),\qquad
T(t)=\begin{cases}(t+1)(t+2)/2&t\ge0,\\0&t<0.\end{cases}
]
A nonzero collision exists exactly when U≥N, V≥M, and B≥d, and the single generator attains all three boundary thresholds simultaneously. More generally, in a weighted exponent budget w₁i+w₂j≤B with w₁,w₂>0, each direction contributes max(w₁n_r,w₂m_r). This gives an explicit additive price for a bank under a joint shape limit. The integer collision can be obtained by splitting the area-weighted polynomial into its positive and negative multiplicities after clearing a common power of two.

The geometry here describes exact placement laws; it does not assume samples of a noisy reliability curve suffice to recover those laws.
