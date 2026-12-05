# Triangular storage, Platonic lattice chambers, and the Mittenpunkt norm

This extends the [Pollock–Gauss circle transfer](../pollock_gauss_circle_gap_spectrum_20261129/README.md), the [Pell tournament face](../golden_105_210_pell_packing_20261204/PELL-TOURNAMENT-FACE.md), and the [Golden lattice index comparisons](../golden_105_210_pell_packing_20261204/CONSECUTIVE-SUM-PRODUCT.md). The central new fact is that the modular phase of a right triangle's Mittenpunkt has a natural metric of discriminant **−7**.

## 1. What the triangular tiling actually compresses

A binary matrix with an independently chosen diagonal and both directed comparisons has \(n^2\) bits. A labelled tournament has \(A_{ii}=0,\ A_{ij}+A_{ji}=1\) over the integers. One half of the square determines the other half and diagonal, so the exact information is \(\binom n2\) bits. Once a directed Hamilton order is supplied, another \(n-1\) bits are prescribed: the free triangle is \(\binom{n-1}{2}\) bits. This is optimal for that marked family, since all \(2^{\binom{n-1}{2}}\) fillings occur. The mark is essential: forgetting it is many-to-one, and a generic square binary matrix obeys none of these constraints.

Disk and ball counts have a different but related compression: quotient by a finite symmetry group, store one chamber, and recover all points with their orbit weights. At a mirror the orbit is smaller. This is the analogue of retaining marks/stabilizers when passing from tilings to metagraph nodes, not a bit-by-bit isomorphism with lattice points.

For the square lattice, using open chamber \(0<y<x\), the exact disk count is
\[
1+8\,\#\{0<y<x,\ x^2+y^2\le R^2\}
+4\lfloor R\rfloor+4\lfloor R/\sqrt2\rfloor.
\]
For \(L=\mathbb Z+\mathbb Z\zeta,\ \zeta=e^{\pi i/3}\), use the 30-degree open chamber with integer coordinates \(0<b<a\) and norm \(a^2+ab+b^2\). The corresponding formula is
\[
1+12\,\#\{0<b<a,\ a^2+ab+b^2\le R^2\}
+6\lfloor R\rfloor+6\lfloor R/\sqrt3\rfloor.
\]
The mirror terms are exact. The curved boundary in the chamber is still a lattice-discrepancy problem. An example with an actual tournament move is the prior Pollock card census: odd–odd lattice points enumerate a particular guarded two-row gap family, with reduced weights on its diagonal; the prior dyadic identity transfers an error exponent in both directions. It is not an error improvement.

## 2. Exact triangle ↔ circle identities at the regular centers

Let \(N_L(R,c)=\#\{\lambda\in L:\|\lambda-c\|\le R\}\). The centroid, orthocenter, incenter and Mittenpunkt of the equilateral triangle \(0,1,\zeta\) coincide at \(g=(1+\zeta)/3\). The lattice \(L+\mathbb Zg\) equals \(gL\): \(g^2=\zeta/3\), \(g\zeta\equiv-g\bmod L\), and the inclusion has index three. Its three cosets are \(0,\pm g\). Hence
\[
N_L(\sqrt3R,0)=N_L(R,0)+2N_L(R,g).
\]
For the square case, \(g_2=(1+i)/2\) gives \(g_2\mathbb Z[i]\) with two cosets, so \(N(\sqrt2R,0)=N(R,0)+N(R,g_2)\). After subtracting area/determinant main terms, the same identities hold for discrepancies. In either case an \(O(R^\theta)\) bound for the special translated count is equivalent to the bound for the unshifted count, for \(\theta>0\): one direction subtracts adjacent scales, and the other telescopes them down to a bounded radius. The Eisenstein and square formulas are separate transfers, not a claim that the two unshifted errors equal one another.

## 3. Four centers on an integer right triangle

Use \(A=(0,0), B=(u,0), C=(0,v)\), with primitive Euclid parameters \(p>q>0\), coprime and of opposite parity:
\[
u=p^2-q^2,\ v=2pq,\ w=p^2+q^2,\quad
r=q(p-q),\quad s=p(p+q).
\]
The orthocenter is 0, the incenter is \((r,r)\), and the centroid is \((u,v)/3\). Modulo \(\mathbb Z^2\), the first two shifts agree with the original disk and the centroid has order three (exactly one leg is divisible by three). By [Kimberling's X(9) coordinates](https://faculty.evansville.edu/ck6/encyclopedia/index.html), the Mittenpunkt uses barycentrics \(a(s-a):b(s-b):c(s-c)\) for opposite side lengths \(a,b,c\). This gives
\[
M=\frac{s}{D}(u-r,v-r),\qquad D=s+w=2p^2+pq+q^2.
\]
To obtain the coordinate formula, the denominator of the barycentric normalization is \(2r(s+w)\) on a right triangle and \(uv=2rs\). To get the *exact* denominator of the point, note \(\gcd(s,w)=1\) and
\((u-r,v-r)=(p(p-q),q(p+q))\) is a primitive vector. Thus \(M\) has order precisely \(D\) modulo the square lattice. Also \(D\not\equiv0\bmod3\): if one parameter vanishes mod 3 the other contributes a nonzero square, and otherwise \(D\equiv pq\). The centroid and Mittenpunkt phases therefore form an independent group of \(3D\) cosets.

| Triangle | \(p,q\) | exact order \(D\) of \(M\) |
|---|---:|---:|
| \(3,4,5\) | 2,1 | 11 |
| \(5,12,13\) | 3,2 | 28 |
| \(7,24,25\) | 4,3 | 53 |
| \(20,21,29\) | 5,2 | 64 |
| \(15,112,113\) | 8,7 | 233 |
| \(16,63,65\) | 8,1 | 137 |
| \(41,840,841\) | 21,20 | 1702 |

For the \(3,4,5\) triangle with the horizontal leg 4, \(G=(4/3,1)\), \(H=(0,0)\), \(I=(1,1)\), \(M=(18/11,12/11)\). The last phase is \((7,1)/11\), so summing over its shifts keeps exactly the dual Fourier modes \(7a+b\equiv0\bmod11\); adding the centroid average also requires \(a\equiv0\bmod3\). In general the averaging rule follows by summing roots of unity over a cyclic group.

## 4. The relevant circle is of discriminant −7

The ordinary square metric is never the metric that makes this Mittenpunkt shift a similarity. Put \(W=(u-r,v-r)\). Modulo \(D=w+s\), use \(s\equiv-w,\ r=s-w\equiv-2w\). Then \(W_1+W_2=w\) and \(W_1W_2=rs\equiv2w^2\), so
\[
W_1^2+W_2^2\equiv-3w^2\pmod D,\qquad \gcd(w,D)=1.
\]
A superlattice \(L'=\mathbb Z^2+\mathbb ZM\) similar to the Euclidean square lattice would be invariant under the quarter-turn \(J\). For the primitive residue vector \(W\), this would require \(JW\) proportional to \(W\) modulo \(D\), hence \(D\mid\det(W,JW)\). The congruence would force \(D\mid3\), impossible. Thus even the order-64 and order-233 cases do not give Gaussian disk dilations.

A different fixed metric works for **all** these shifts. Write \(\omega=(1+\sqrt{-7})/2\), with \(\omega^2-\omega+2=0\). Then
\[
D=\operatorname{Norm}_{\mathbb Q(\sqrt{-7})}(q+p\omega).
\]
Here \(p\) is invertible modulo \(D\). Modulo \(D\), the two components of \(W/w\) are \(1-\alpha,\alpha\), with \(\alpha=-q/p\): the second identity is \(p(v-r)+qw=qD\). The mode \((a,b)\) survives the Mittenpunkt average iff \((p+q)a-qb=0\bmod D\). Under \(F(a,b)=a+(b-a)\omega\), the surviving modes are exactly the principal ideal \((q+p\omega)\). In fact evaluation \(\omega\mapsto\alpha\) is a surjective ring map to \(\mathbb Z/D\mathbb Z\); the ideal is in its kernel and the norm gives the same index \(D\).

Consequently, for the fixed form \(Q(a,b)=|F(a,b)|^2=2a^2-3ab+2b^2\), the surviving modes inside \(Q\le R^2\) count **exactly** the original modes inside \(Q\le R^2/D\). On the primal side let \(N_*(R,c)\) count integer points in the ellipse \((x-c)^tQ_{\mathrm{mat}}^{-1}(x-c)\le R^2\), where \(Q_{\mathrm{mat}}^{-1}=\frac17\begin{pmatrix}8&6\\6&8\end{pmatrix}\). Dualizing that similarity gives
\[
\sum_{j=0}^{D-1} N_*(R,jM)=N_*(\sqrt D R,0).
\]
This is a literal change of geometry determined by the center: **−4** for the usual Gaussian square, **−3** for the equilateral centroid, and **−7** for the primitive right-triangle Mittenpunkt in the indicated elliptical metric. No new Gauss circle error bound is claimed.

An arithmetic check: for an odd prime divisor \(\ell\ne7\) of \(D\), \(4D=(2q+p)^2+7p^2\) forces \((-7/\ell)=1\), equivalently \(\ell\equiv1,2,4\bmod7\). At \(\ell=7\) the valuation is at most one, since \(p,q\) are coprime. The appearing 53, 64 and 233 are thus within a common norm theorem, without equating their roles in the older tournament probes.

## 5. Platonic extension: scalar chambers, angular harmonics, and the obstruction at five

For the cube/octahedron symmetry on \(\mathbb Z^3\), store \(0\le c\le b\le a\). The weight is \(2^{\#\text{nonzero}}\cdot 3!/\prod_v m_v!\), with \(m_v\) the multiplicity of each coordinate value among \(a,b,c\). The cube \(a\le R\), the octahedron \(a+b+c\le R\), and the Euclidean ball \(a^2+b^2+c^2\le R^2\) share the same chamber and differ only in the radial constraint. For integer \(R\), the unweighted cube chamber is exactly the tetrahedral number \(\binom{R+3}{3}\); its weighted total is \((2R+1)^3\). The closed integer octahedron is \(O(R)+O(R+1)\) for \(O(j)=j(2j^2+1)/3\): its \(r\)-th shell has \(4r^2+2\) points for \(r\ge1\). In two dimensions the unweighted square chamber is triangular. In general an ordered nonnegative \(d\)-tuple bounded by \(R\) becomes a \(d\)-simplex via successive differences. This cleanly separates the simplex dimension axis from the change of metric and shape; it does not imply an additive Pollock bound.

There is also an angular comparison. The first nonconstant invariant angular harmonics in square and triangular disk averaging have degrees 4 and 6 respectively, by rotations of order four and six. For the Platonic rotation groups, the first invariant spherical-harmonic degrees are **3 for the tetrahedron, 4 for the cube/octahedron, 6 for the dodecahedron/icosahedron**. They follow by averaging \(\chi_\ell(\theta)=1+2\sum_{j=1}^{\ell}\cos(j\theta)\) over each group's rotation angles. For example, the icosahedral counts are \(1,15,20,12,12\) at \(0,\pi,2\pi/3,2\pi/5,4\pi/5\), whose averages in degrees 0 through 6 are \(1,0,0,0,0,0,1\). Angular cancellations alone do not control the constant radial discrepancy.

No full rank-three lattice has the fivefold symmetry: a \(72^\circ\) rotation has trace \(\varphi\), whereas a lattice automorphism has integer trace. A precise **six-dimensional** alternative is to take the integral span of \((v,v')\) over icosahedron vertices \(v=(0,\pm1,\pm\varphi)\) and cyclic coordinate orders, with \(v'\) its golden conjugate. This lies in the Minkowski lattice of \(\mathbb Z[\varphi]^3\), and the generator pairs impose exactly three coefficient-parity conditions, hence index eight and covolume \(8\cdot5^{3/2}\). To see the parity conditions, for each cyclic coordinate pair the span of all sign choices \((\pm1,\pm1)\) in its two coefficient coordinates consists precisely of pairs of equal parity. All six coefficient coordinates occur in three disjoint pairs. Icosahedral symmetries have matrices over \(\mathbb Q(\sqrt5)\) because they permute the vertices and a basis can be chosen among the vertices; the conjugate matrices are also orthogonal. Thus the count with both physical and conjugate norms \(\le R\) has full icosahedral symmetry and
\[
\frac{2\pi^2}{9\cdot5^{3/2}}R^6+O(R^5)
\]
by thickening the boundary by a fixed fundamental-cell diameter. The physical projection alone contains the dense subgroup \((2\mathbb Z+2\varphi\mathbb Z)^3\). Forgetting the extra coordinates produces infinitely many projected points per ball and destroys this counting problem. As with dropping the Hamiltonian mark, this is a case where *which* information is retained matters more than the nominal dimension of the encoding.
