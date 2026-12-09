# The balanced divisor family as a Fano plane with a marked carry

2026-12-09. Extends the [original square-class and support projections](source_sink_fano_seven_divisors_20261201/README.md), [Fano quadrangle holonomy](fano_quadrangle_defect_collatz_holonomy_20261204/README.md), [aliquot divisor faces](aliquot_isogeny_divisor_faces_20261201/README.md), [toric Keller tests](catalan_carmichael_torus11_runner_20261129/README.md), and [Jacobian-one branch lift](collatz_jacobian_lift_and_normalized_height_20261209.md). The two new comparisons are an incidence completion in PG(3,2) and a specific lost line whose determinant is the degree-two torus obstruction. Neither is a proof or counterexample to the complex planar Jacobian conjecture.

## 1. Seven Fano points, three lifted points, one missing corner

Let \(N=p^2qr\) with distinct primes and mark p as the repeated one. For a divisor \(p^a q^b r^c\), use binary bits
\[
 (x,y,b,c)=(a\bmod2,\lfloor a/2\rfloor,b,c)\in\mathbb F_2^4.
\]
Write \(P,Q,R\) for the three prime directions and \(E\) for the high p-bit. Put \(H=\langle P,Q,R\rangle\), \(W=\langle Q,R\rangle\), and \(A=E+W\). The seven nontrivial squarefree divisors are \(H\setminus\{0\}\), exactly the seven points of the Fano plane, with line operation XOR. The proper nonsquarefree divisors \(p^2,p^2q,p^2r\) are three vertices of the affine quadrangle A; its missing apex
\[
 w=E+Q+R
\]
is the excluded top divisor N. The divisor 1 is *not* that missing apex; it is the origin of H and has been removed to pass to projective points. This construction exhibits the \(F=U+S=3+7\) comparison on the whole balanced three-prime family. In the terminology of the [divisor balance note](aliquot_220_820_double_null_log_zeta_20261209.md), the prime and prime-cube branches lack this seven-point squarefree plane.

**The incidence can be reconstructed from the unmarked ten-point set inside PG(3,2).** The Fano plane H is its only full projective plane: any other plane meets H in a line and requires four points outside H, but there are only three. Pairwise sums of the three outside points recover all of \(W\setminus\{0\}\); their triple sum recovers the missing apex w. Each pair of outside points determines one additional projective line, whose third point is its sum in W. Any line not contained in H has two points outside H, so these are the only additional lines. Thus the ten points support ten lines, but the incidence is not the Desargues configuration: the three points of \(W\setminus\{0\}\) have degree 4, the four in \(H\setminus W\) have degree 3, and the three outside have degree 2. On restoring w, the six edges of the affine quadrangle give the three directions in W in opposite pairs. This is the exact three-plus-one picture, not an identification with a complete tournament.

**The projective stabilizer is \(S_4\).** A symmetry must preserve H and W and fix w, by reconstruction. Conversely any linear automorphism of H preserving W extends uniquely by fixing w and preserves the set, because the three external points are \(w+(W\setminus\{0\})\). The restriction acts on the four points \(H\setminus W\) as the full affine group of a binary affine plane, of order \(4\cdot6=24\); this action is faithful since the four points span H. Marking the repeated-prime point \(P\in H\setminus W\) reduces it to the point stabilizer \(S_3\). Marking all three prime directions leaves no symmetry. This is a projective stabilizer of the divisor *encoding*, not an automorphism group of the divisibility poset or of an ordinary tournament.

Two additional graphical controls:

* The full divisibility Hasse graph is \(P_3\square C_4\): draw three concentric squares with radial edges between successive layers. The proper-divisor graph is planar. The Fano incidence graph is not (14 vertices, 21 edges, girth six), so the projective lines are not the edges of that planar Hasse diagram.
* Evaluating binary linear functionals on the ten proper-divisor columns gives a binary code of dimension four and weight polynomial \(1+z^3+z^4+6z^5+6z^6+z^7\). A nonzero functional on H contributes four ones there. If it vanishes on W, its two extensions contribute 0 or 3 further ones; otherwise they contribute 1 or 2. The lone nonzero functional vanishing on H reads exactly the three excess points. Restoring the apex gives \(1+2z^4+12z^6+z^8\): the three-bit carry column becomes weight four and all weights become even. This is a distinct code from the older Fano line-orientation/Hamming code. For a finite check use bitmasks 1,…,7 and 8,10,12, restore 14 for the apex, and enumerate all triples with XOR zero and all sixteen dot-product masks. This gives degree multiset 2³,3⁴,4³ and both displayed weight polynomials.

## 2. The p-adic carry has an exact planar lift

The full marked exponent group before deleting out-of-range powers can be modeled by \(\mathbb Z/4\times(\mathbb Z/2)^2\). This identifies the exponent bits, not the actual positive monoid of divisors. Reading just parity gives the Fano space; multiplying the prime powers introduces the high-bit correction \(x x'\) in the p coordinate when adding two low bits \(x,x'\). It is the length-two binary carry (the addition law of \(W_2(\mathbb F_2)=\mathbb Z/4\) in these coordinates), and a symmetric normalized group 2-cocycle. It is not a change of frame: any normalized coboundary is zero on \((x,x)\), while the carry at \((1,1)\) is one. A Fano line has product a square because every prime appears either zero or twice. Exactly six of the seven lines carry p once into the high bit; the sole no-p line is \(W\setminus\{0\}\).

Adding one to the p-exponent is the planar polynomial shear/translation
\[
 T(x,y)=(x+1,y+x)\quad\text{over }\mathbb F_2.
\]
Its ordinary Jacobian determinant is 1, it is invertible, and the square is \((x,y+1)\), so its order is four. The **same polynomial** over \(\mathbb Z\) is an automorphism, and
\[
 T^n(x,y)=(x+n,\ y+nx+\tbinom n2)
\]
has infinite order in characteristic zero. Restricting the four-state cycle to the three allowed p-exponents does not give a self-permutation: the fourth state is excluded by the divisibility bound. As in the [Collatz Jacobian-one lift](collatz_jacobian_lift_and_normalized_height_20261209.md), a local determinant can be 1 without carrying global address legality. Here the polynomial lift exists because it is triangular, unlike gluing the parity-selected Collatz branches into one polynomial.

## 3. The exceptional line is exactly the square-extraction map

Lift the seven nonzero binary coordinate columns to the 0/1 columns over the integers. Six Fano triples still have zero determinant: in each, one column is the ordinary sum of the two disjoint-support columns. The seventh line is the three pair products \(pq,pr,qr\). Its column matrix has determinant −2:
\[
 \begin{pmatrix}1&1&0\\1&0&1\\0&1&1\end{pmatrix}.
\]
It is exactly the **one** binary line whose incidence becomes a rank-three determinant in this integral lift. It fails already modulo 4. In fact there is no way to lift all seven incidences over \(\mathbb Z/4\) while retaining the special fibre and a marked basis. Normalize the three basis columns by an invertible change of coordinates. The lines through basis pairs force the three pair columns to have their corresponding supports, with odd entries there. Diagonal scaling and column units normalize the first two pair columns to \((1,1,0),(1,0,1)\). The lines to the remaining point force its three coordinates equal and odd; its line with the first basis point forces the third pair column to be \((0,1,1)\) up to a unit. The determinant −2 then cannot vanish. The same reasoning over a field of characteristic different from 2 is the familiar nonrepresentability of the Fano matroid.

This determinant computes a concrete algebraic operation. From the multiplicative edge labels of a triangle,
\[
 (A,B,C)=(pq,pr,qr),\qquad AB/C=p^2,\quad AC/B=q^2,\quad BC/A=r^2.
\]
The three marked vertices can be recovered only up to simultaneous sign as algebraic data. For the divisor problem only the square of the marked p is admitted; its two one-prime extensions and the top complete the affine quadrangle above. Thus the non-lifting Fano line is precisely the information channel that exposes the extra square.

For generic coordinates the map \((x,y,z)\mapsto(xy,xz,yz)\) has this logarithmic determinant and is a degree-two isogeny of tori. Over odd characteristic its kernel is the simultaneous sign, while in characteristic 2 it is radicial on the torus with nonreduced kernel \(\mu_2\), not a degree-one algebraic map just because it is injective on points. On the slice \(xy=A\), take \(u=xz,\ v=z/x\) by dividing the third output by A. The two-variable comparison is
\[
 (x,z)\longmapsto (u,v)=(xz,z/x),\qquad J_{\rm ordinary}=2v,\quad J_{\log}=2.
\]
Source coordinate change \((x,z)\mapsto(x,xz)\) and target coordinate change \((u,v)\mapsto(u/v,u)\) put it in the form \((x,s)\mapsto(x^2,s)\) on the torus. This is the quadratic counterpart of the [previous degree-eleven Catalan torus model](catalan_carmichael_torus11_runner_20261129/README.md). Extending the displayed square map to the plane gives Jacobian \(2x\), vanishing at the omitted axis. The reciprocal original chart is not polynomial on that axis either. For any polynomial monomial pair \((x^a y^b,x^c y^d)\), a nonzero constant ordinary Jacobian requires \(a+c=b+d=1\), leaving only coordinate axes and exchange (up to scalars). Thus the square-extraction mechanism cannot be a planar monomial Keller counterexample. The [higher-dimensional counterexamples](https://arxiv.org/abs/2608.00222) do not settle the planar problem.

**Exact determinant cost at the dyadic overlap.** In the torus normal form put \(B=A[t]/(t^2-h)\) with h a unit on the target torus. The relative differential module is \(B/(2)\,dt\) since t is a unit, while the trace pairing in the integral basis \((1,t)\) has matrix \(\operatorname{diag}(2,2h)\) and discriminant \(4h\). The derivative ideal costs one factor of 2, and the determinant of the rank-two comparison costs two. This is a local instance of the [ordered overlap determinant accounting](ordered_overlap_jet_lattice_nonvanishing_20261209.md), not a global sections inequality.

For 820, the pair labels are \(10,82,205\); \(10\cdot82/205=4\) is the p-square, whereas the other two extractions give 25 and 1681 and are outside the divisor lattice. The final picture uses three genuinely different operations: XOR on the Fano projection, a triangular Jacobian-one carry on marked exponent bits, and quadratic torus descent on actual multiplicative labels. They cannot be substituted for one another.
