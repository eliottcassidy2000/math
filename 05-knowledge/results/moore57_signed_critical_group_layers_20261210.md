# Root-free monodromy pairing of a hypothetical Moore-57 graph

2026-12-10 · Ramanujan · conditional on existence. The [archived Moore-57 Smith form](moore57_switching_flags_20261124/LOCAL-SMITH.md) already gives the abstract critical group. Here we refine it by giving the isometry type of its **symmetric monodromy pairing**, not just its cyclic factors. The [full eigenlattice discriminants](moore57_full_eigenlattice_projector_discriminants_20261210.md) supply the signed data; [Heraclitus's weight-90 equality case](https://github.com/eliottcassidy2000/math/commit/8612a565e47342667ad23c3de969e4434a8d99ca) suggests keeping the actual pairing when transporting a code to an integral lift.

Let \(S=A-7I\), \(e=R_5=\mathrm{rank}_{\mathbb F_5}S\), and let \(\delta\) be the Legendre sign of the nondegenerate quotient of the symmetric matrix \(S\bmod5\). Use the positive Laplacian \(L=57I-A\). For a cyclic order-\(p^k\) block with monodromy value \(u/p^k\) on its generator, the sign used here is \((u/p)\), **without** the factor \(1/2\) of the lattice Gauss convention. For several blocks of a given order, take the product.

| Order of a cyclic summand | Multiplicity | Pairing on this layer |
|:--|:--|:--|
| \(2\) | \(1728\) | alternating (symplectic) |
| \(5\) | \(1521-e\) | determinant sign \(\delta\) |
| \(25\) | \(1730-e\) | determinant sign \(-\delta\) |
| \(125\) | \(e-2\) | determinant sign \(\delta\) |
| \(13\) | \(1519\) | determinant sign \((-1)^{e+1}\) |

There are no other primes. For any rank-zero odd layer the empty determinant is understood to have sign \(+1\); in particular, if \(e=1521\) the formula forces \(\delta=+1\). For odd primes a fixed-order pairing diagonalizes into cyclic terms and is classified by dimension and determinant square class over the residue field (unit squares lift). At 2 we only assert the bilinear pairing, not a quadratic refinement.

## 1. The inverse between the two integral modules

Set \(n=3250,\ U=\mathbf1^\perp\cap\mathbb Z^n,\ V=\mathbb Z^n/\mathbb Z\mathbf1\). Dot product identifies \(U\) with \(V^\vee\). The map \(L:V\to U\) gives a symmetric Gram form on \(V\), and its discriminant pairing is graph monodromy (see [Shokrieh, generalized-inverse formula](https://arxiv.org/abs/0907.4764)). The spectral identity gives
\[
 L(115I-L)=nI-J.
\]
Consequently for \(x,y\in U\) the pairing is
\[
 \lambda(x,y)=\frac{x^t(115I-L)y}{n}\pmod{\mathbb Z}.
\]
This formula gives exponent dividing \(n\). It also makes the 2-primary pairing alternating: at 2, scale by 2 and reduce the numerator mod 2; \(115I-L=58I+A\) then has zero diagonal. The nullspace is factored out when passing to the elementary 2-primary group.

At 5, scale by 125 and reduce mod 5. This bilinear form vanishes exactly on the lower orders and induces the residue pairing on the order-125 layer. On \(U\bmod5\) its representing matrix is \((115I-L)/26=S\bmod5\). From \(S^2=J,\ S\mathbf1=0\bmod5\), the full \(S\)-radical lies in \(U\bmod5\); the image of \(U\) in the nondegenerate quotient is the perpendicular hyperplane of the nonzero isotropic class of \(S e_v\) for any coordinate \(v\). Its restriction removes one hyperbolic plane, so has rank \(e-2\) and keeps sign \(\delta\) because \(-1\) is a square mod 5. The order-125 line of the table follows without a Smith reduction.

For context, the reduced Gram rank mod 5 is \(e\) since the constant line lies in the radical of the original Laplacian at 5 and can be removed by taking a complement representing \(V\). The total number of nonunit factors is \(3249-e\). The eigenvalues \(50,65\) have multiplicities \(1729,1520\); the matrix-tree product \(50^{1729}65^{1520}/n\) gives total 5-valuation \(4975\). With the deepest multiplicity already known, the lower two multiplicities follow. Its valuations at 2 and 13 are \(1728,1519\); both prime exponents are at most one.

## 2. Recover the shallow signs from the integral eigenlattices

Use \(E_\pm\) for the full 7 and \(-8\) eigenlattices of \(A\) with their ambient dot product, and write \(r=R_3-1\), which is even. Their determinants are \(2\,3^r5^{e+1}\) and \(13\,3^r5^{e}\), respectively. At 5 the dot-product discriminants have elementary part \(t=e-2\) of Gauss sign \(\delta\), plus one higher cyclic part of bilinear square type (its Gauss coefficient is a nonsquare, so multiplying by \(2\) yields a square). Thus in the local dot-product Gram forms the nonunit elementary layer has determinant sign \((-1)^t\delta\) and the higher unit coefficient has sign \(+1\). Here inversion from Gram to discriminant leaves a Legendre sign unchanged.

The prime-to-5 unit determinants of the **full** eigenlattice Grams have sign \(-1\) after removing powers of 5: \(2,13\) are both nonsquares at 5, and \(3^r\) is a square. It follows that the *unimodular Jordan summand* in each \(E_\pm\) has sign \(-(-1)^t\delta\). Its dimension is \(a_+=1730-e\) or \(a_-=1521-e\).

A unimodular dot-product summand \(M\) of either integral eigenlattice splits integrally from the full ambient \(\mathbb Z_5^n\) by orthogonal projection. The constants lie in its orthogonal complement. Its contribution therefore also splits from the reduced Laplacian lattice \(V_{\mathbb Z_5}\), with form \(50\) times its dot Gram for plus, \(65\) times for minus. Their dimensions exhaust the already known counts of order-25 and order-5 factors, respectively. Since \(50/25=2\) and \(65/5=13\) are nonsquares at 5, the signs are
\[
 -(-1)^{t+a_+}\delta=-\delta,\qquad
 -(-1)^{t+a_-}\delta=\delta
\]
using \(t+a_+=1728\) and \(t+a_-=1519\). As a check the product of unit, shallow, middle and deep signs at 5 is \(\delta\cdot\delta\cdot(-\delta)\cdot\delta=-1\), agreeing with the 5-unit part \(2^{1728}13^{1519}\) of the matrix-tree product.

For the order-13 layer the same argument splits the dot-unimodular part of \(E_-\), of dimension 1519. Its single nonunit 13-component has square coefficient \(4\), so its unimodular determinant has sign \((3^r5^e/13)=(-1)^e\). Scaling by \(65/13=5\) contributes \(-1\), since \(5\) is a nonsquare at 13 and 1519 is odd.

**Next test.** Compute the order-25 layer directly from the first Bockstein of the mod-5 Laplacian, and compare with this \(-\delta\) prediction. That would allow a matrix-level falsification test that does not construct either rational eigenlattice. The present signed form, like the abstract critical group, is a necessary condition only.
