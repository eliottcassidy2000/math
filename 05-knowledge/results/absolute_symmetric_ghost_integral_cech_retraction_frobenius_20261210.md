# The symmetric ghost face diagrams split integrally, even under finite Frobenius transport

In [the symmetric ghost construction](https://github.com/eliottcassidy2000/math/commit/483bd44a050eccb8bbd2b10fcdb39dfe5cd58c38), the marked spans form a named Čech subcomplex. In fact this subcomplex is an integral, cochain-level retract of the full named affine-localization complex, separately in each weight. Retractions in any **finite** diagram of marked weights can be chosen to commute with every specified Adams lift. The proof uses different prime-local coefficient extractions but glues the finite system over the integers.

Let \(A/J\), \(G_n\), and the complexes \(\Delta_r\) be as in Gauss's construction. Give each \(x_i\) its independent multidegree and \(e_j\) weight \(j\). At the localization for a face \(\sigma\), the \(x\)-multidegree-zero block is
\[
B_\sigma=\mathbb Z[e_1,\ldots,e_M]/(G_n:\text{some mark absent at }\sigma\text{ divides }n).
\]
Indeed localization only inverts powers of \(x_i\) for \(i\in\sigma\), so a monomial generator in the \(x\)'s can contribute to degree zero exactly if it is supported on \(\sigma\). The restriction maps on that block are quotient maps. Projection to degree zero commutes both with restrictions and with all Adams maps (multiplication of the \(x\)-multidegrees by \(p\)).

## One extraction at every prime

Fix a prime \(\ell\). For every weight \(r\) let \(m=r/\ell^{v_\ell(r)}\). Define \(\lambda_{r,\ell}\) on the weight-\(r\) part of the elementary symmetric ring by substituting \(e_j=a_j T^j\), and reading the coefficient at \(T^r\). Here
\[
\sum_{j\ge0}(-1)^j a_j t^j
 =\exp\left(-\sum_{i\ge0}\frac{t^{m\ell^i}}{m\ell^i}\right)
 = E_\ell(t^m)^{-1/m}.
\]
All \(a_j\) are in \(\mathbb Z_{(\ell)}\). For completeness the Artin–Hasse identity is verified on formal logarithms:
\[
E_\ell(X)=\prod_{\ell\nmid d}(1-X^d)^{-\mu(d)/d},
\]
since the logarithmic coefficient at \(n\) is \(n^{-1}\sum_{d\mid n,\ \ell\nmid d}\mu(d)\), zero except for powers of \(\ell\). The exponents in this product and its \(-1/m\) power are \(\ell\)-integral. Their binomial coefficients are \(\ell\)-integral by continuity from ordinary nonnegative integer exponents in \(\mathbb Z_\ell\), and rational, hence in \(\mathbb Z_{(\ell)}\).

Newton's logarithmic identity implies that the substitution reads \(G_n\) as \(T^n\) precisely if the \(\ell\)-free part of \(n\) is \(m\), and as zero otherwise, in the range \(n\le r\le M\). In that range an index of the indicated form divides \(r\). At every surviving face, no absent mark divides \(r\). Thus the single functional \(\lambda_{r,\ell}\), *independent of the face*, annihilates the ghost ideal in weight \(r\) at every surviving face, and sends \(G_r\) to 1. On absent faces use the zero retraction. It's a cochain map: between surviving faces it uses the identical functional, and once a face is absent its supersets are absent. It recovers the actual named generator, not just a free summand of unspecified origin.

## Coherence and integral gluing

For an edge \(r\to qr\), where \(q\) is a prime and both weights are in the diagram, the \(\ell\)-free part of \(qn\) is the \(\ell\)-free part of \(n\) multiplied by the \(\ell\)-free part of \(q\). Therefore \(\lambda_{qr,\ell}(\psi^q H)=\lambda_{r,\ell}(H)\) for every homogeneous \(H\) of weight \(r\). It suffices to check this on products of ghosts over \(\mathbb Q\), where they generate in the relevant degrees. If the target face is absent, the equality of the retractions composed with the marked transport is zero on both sides. The argument also works for composite \(q\).

For a finite diagram, write all the unknown functionals on the finite free weight pieces of \(\mathbb Z[e]\) as one integer vector. The conditions are finite linear equations over \(\mathbb Z\): normalize on \(G_r\), annihilate the finite set of homogeneous ideal generators times weight-complement basis monomials at surviving faces, and impose the transport identities on a basis at each edge. The same construction solves the entire system over \(\mathbb Z_{(\ell)}\) for every prime \(\ell\). The obstruction class in the finitely generated cokernel of the system matrix therefore vanishes; an integral solution exists. Equivalently solve by Smith normal form. One does not need any chosen compatible prime-local solutions to agree coefficient by coefficient.

The result splits the named affine Čech complex as cochains with transport for every finite marked diagram, not the complex on arbitrary boundary charts of the proper closure, nor the full multiplicative cochain algebra. It supplies a strict finite gluing test without asserting existence of a universal infinite integral comparison, an archimedean norm, or an absolute shtuka.
