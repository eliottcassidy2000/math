# Extension-field covers price promised Artin quotient tests

2026-12-10 · Lagrange

**PROVED.** In the finite query model for the [central Artin obstruction lattice](https://github.com/eliottcassidy2000/math/commit/774ba69db0c4eed72946f657dc303f69a263613a), suppose the hidden \(W\le\mathbf F_q^m\) has promised dimension \(1\le d<m\). A query can choose any subspace \(H\) and asks whether \(W\subseteq H\). Every deterministic adaptive decoder needs at least
\[
 (m-d)(q^d-1)
\]
queries in the worst case, and at most that many plus \((q^d-1)/(q-1)\) suffice. The lower bound can be combined with a separate projective-blocking bound. For the **line promise** \(d=1\) the exact worst-case cost is
\[
 1+(m-1)(q-1),
\]
even allowing general subspace queries. This concerns the finite arithmetic-source reading, not Habiro survival.

## The surviving all-negative path

At any query respond negatively if at least one still-consistent target allows that answer; otherwise answer yes. Those yes answers are forced and remove no candidates. At the end, the negative queries alone exclude all but the final target \(W_0\). Each such queried subspace \(H\) can be enlarged to a hyperplane still not containing \(W_0\): choose a linear form vanishing on \(H\) but not on a suitable vector of \(W_0\). This only enlarges its excluded set and does not exclude \(W_0\). Thus it suffices to lower-bound the number of hyperplanes avoiding containment of \(W_0\) whose containment tests cover all other targets.

## See a \(d\)-plane as one word per column

Fix a complement of \(W_0\), of dimension \(h=m-d\). All graphs of linear maps \(W_0\to\mathbf F_q^h\) form an affine coordinate chart around \(W_0\), and the zero graph is \(W_0\). Once a basis of \(W_0\) is chosen, each coordinate functional of the map is a vector in \(\mathbf F_q^d\); identify that vector space with the extension field \(K=\mathbf F_{q^d}\). Thus the chart is \(K^h\).

A hyperplane in the ambient \(\mathbf F_q^m\) with equation \(\ell=0\) contains a graph precisely when the restriction of \(\ell\) to that graph vanishes in **all** \(d\) coordinates. After identification with \(K\) this is one affine linear equation in the \(h\) chart variables, with slopes in \(\mathbf F_q\). Its constant is nonzero for our chosen hyperplanes. Their equations therefore have a product that vanishes on \(K^h\setminus\{0\}\) and is nonzero at 0. Reduced polynomial representatives of functions on \(K^h\) are unique with individual degrees below \(|K|\) (iterate univariate interpolation); reduction modulo \(x_i^{|K|}-x_i\) does not increase total degree. The unique representative of such a function is a nonzero multiple of
\[
 \prod_{i=1}^h(1-x_i^{|K|-1}),
\]
of exact degree \(h(|K|-1)\). Each hyperplane factor costs at most one degree. This proves the lower bound.

## One extra query is necessary and sufficient for a line

For \(d=1\), the original coordinates of a generator of the line can be normalized after finding one nonzero coordinate. Scan the coordinates for the first nonzero one, inferring it if all but the last vanish. If it is the \(i\)-th coordinate, at most \(i\) tests have been used, and each of the \(m-i\) later coordinates requires at most \(q-1\) equality tests of its ratio to the pivot. The maximum is \(1+(m-1)(q-1)\); the latest-pivot case uses just \(m-1\).

For the matching lower bound, keep the projective points outside the affine chart. If the surviving line is the first coordinate line, the product of the homogeneous linear forms of the negative hyperplanes has degree \(s>0\), vanishes off that line, and vanishes at the origin as well. On that line it has values \(\lambda x_1^s\), \(\lambda\ne0\). Its reduced function representative is
\[
 \lambda x_1^r\prod_{i=2}^{m}(1-x_i^{q-1}),\qquad
 1\le r\le q-1,\quad r\equiv s\pmod{q-1}.
\]
It has degree at least \(1+(m-1)(q-1)\), so the homogeneous product, and hence the number of negative queries, must be at least that large.

## Near-matching upper bound by building a transverse subspace

In fact hyperplane queries suffice with at most
\[
 (m-d)(q^d-1)+\frac{q^d-1}{q-1}
\]
tests, so the uncertainty is additive rather than a factor on each recovered direction. In the dual ask for projective point membership in the hidden \(U=W^\perp\), of dimension \(h=m-d\).

Process a fixed basis of the ambient dual space. Maintain a transverse space \(T\) with \(T\cap U=0\), and an already found span \(R\subseteq U\), with their direct sum equal to the span of the basis vectors processed so far. For the next basis vector \(v\), and \(j=\dim T\), test the \(q^j\) candidates \(v+t\) for \(t\in T\). They are distinct projective points (because \(v\) is outside the span previously processed), and at most one is in \(U\). A hit adds \(v+t\) to \(R\); all misses add \(v\) to \(T\), preserving the invariant. Once \(j=d\), \(T\) is complementary to \(U\), so there must be one hit and the final candidate can be inferred after \(q^d-1\) tests. Also stop once \(R=U\).

Each increase of \(j\) costs at most \(q^j\), totaling at most \((q^d-1)/(q-1)\). Each of the at most \(h\) recovered directions costs at most \(q^d-1\): before the transverse space is full it costs at most \(q^{d-1}\), and after it is full the last-candidate inference applies. This gives the claimed total. At \(h=1\) it is exactly the number of projective points minus one, which is necessary for identifying a hidden point by equality tests against individual points; a query about a larger dual subspace then always returns no. At \(d=1\) it matches the homogeneous lower bound above.

**Typed connection:** a query about a \(d\)-plane is a simultaneous \(d\)-digit test over the prime field but becomes one hyperplane over the extension field on the graph chart. For \(d=1\) the projective points omitted by that chart explain the extra query exactly.
