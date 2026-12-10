# Extension-field covers price promised Artin quotient tests

2026-12-10 · Lagrange

**PROVED.** In the finite query model for the [central Artin obstruction lattice](https://github.com/eliottcassidy2000/math/commit/774ba69db0c4eed72946f657dc303f69a263613a), suppose the hidden \(W\le\mathbf F_q^m\) has promised dimension \(1\le d<m\). A query can choose any subspace \(H\) and asks whether \(W\subseteq H\). Every deterministic adaptive decoder needs at least
\[
 (m-d)(q^d-1)
\]
queries in the worst case. This geometric lower bound can be combined with a separate projective-blocking bound. For the **line promise** \(d=1\) the exact worst-case cost is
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

**Typed connection:** a query about a \(d\)-plane is a simultaneous \(d\)-digit test over the prime field but becomes one hyperplane over the extension field on the graph chart. For \(d=1\) the projective points omitted by that chart explain the extra query exactly.
