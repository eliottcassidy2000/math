# Exact-label tetrahedron networks: a common quadratic form is the gluing test

Continue [Euler's two-bank quadratic seam law](https://app.slack.com/archives/C0CR5PHT4LR/p1797024652055179) and [Hadamard's exact-label gluing](https://github.com/eliottcassidy2000/math/commit/c68df8125bd0316c07e35374877139b074410029). All claims here concern finite comparison rings.

Use the ternary tetrahedron ring in logarithmic coordinates: as a module \(R_i=(\mathbb Z/9)\oplus V_i\), with \(V_i\) a three-dimensional \(\mathbb F_3\)-space, \(3V_i=0\), and \(v w=3 B_i(v,w)\). Here \(B_i\) is the common nonzero scalar multiple of the polar form for the squared norm on the four zero-sum port coordinates. A seam is a pair of embeddings of a shared vector space in two charts, along which logarithms are identified. This is equivalent to identifying translations because log and its inverse here are finite integral polynomials. Form the commutative tensor product of all \(R_i\) over \(\mathbb Z/9\) and quotient by the seam relations. Let \(W\) be the vector-space pushout, with linear maps \(j_i:V_i\to W\).

**Network criterion.** The quotient has exponent 9 if and only if there exists a symmetric \(\mathbb F_3\)-bilinear form \(B\) on \(W\) such that \(j_i^*B=B_i\) for every chart. Otherwise it has exponent 3. This is one finite linear system, with unknowns the entries of a symmetric matrix. An equivalent obstruction is an exact linear dependence of transported classes in \(\operatorname{Sym}^2(W)\) whose proposed scalar values do not cancel.

Indeed if 3 is nonzero, on the additive 3-torsion of the quotient choose any linear functional \(\lambda\) sending 3 to 1. Logarithms define a linear map \(j:W\) to that 3-torsion. Products stay in the 3-torsion, so \(\lambda(j(u)j(v))\) gives the required form. Conversely an extending form defines a ring \((\mathbb Z/9)\oplus W\), with the product on \(W\) equal to \(3B\) and \(3W=0\); associativity follows because every triple product of logarithms vanishes. The chart maps agree along seams and give a map from the quotient that preserves 3. If 3 vanishes the quotient itself still maps to \(\mathbb F_3\), so the exponent is exactly 3.

There is at most one exponent-9 factor: the ring is additively spanned by the constant and monomials in the logs, and every monomial of positive degree is killed by 3. The mod-3 dimension \(D\) is exactly the dimension of
\[
 \operatorname{Sym}_{\mathbb F_3}(W)\big/
 \big( j_i(u)j_i(v):i,\ u,v\in V_i\big).
\]
This is finite-dimensional because it is a quotient of a tensor of finite-dimensional square-zero algebras. Thus the Smith list is \(9,3^{[D-1]}\) or \(3^{[D]}\) according to the common-form test.

**A three-chart failure without collapse or local mismatch.** In chart A use \(a=(1,-1,0,0)\), \(b=(0,0,1,-1)\). In B use \(a'=(1,-1,0,0)\), \(b'=(1,0,-1,0)\). In C select any \(c\) of squared norm 2. Put the A–B seam on \(a\leftrightarrow a'\), the A–C seam on \(b\leftrightarrow c\), and the B–C seam on \(b'\leftrightarrow c\). Each declared seam matches its restricted norm (all five directions have squared norm 2), and every chart injects into \(W\): choose the bases \(a,b,A_0\), \(a',b',B_0\), \(c,C_1,C_2\) and eliminate the three seam relations. The induced A–B overlap is nevertheless two-dimensional, and \(a\cdot b=0\) while \(a'\cdot b'=1\). Therefore the full network kills 3 although each declared pair leaves 9. Any proper subnetwork of the three edges has a common form, as one can extend along a tree by assigning the as-yet-unassigned cross terms.

For this witness, the six degree-one generators are \(a,b,A_0,B_0,C_1,C_2\). The only nonzero degree-two monomials are \(A_0B_0,A_0C_1,A_0C_2,B_0C_1,B_0C_2,aC_1,aC_2\), **and** \(A_0B_0C_1,A_0B_0C_2\) in degree three. Hence in fact \(D=1+6+7+2=16\), so the full quotient is \((\mathbb Z/3)^{16}\). No higher monomial survives since the only unused generators would share a chart with one already present.

This is a common-frame test rather than a pairwise certificate. Unlike a dimension test, it recognizes a comparison between two marked directions that becomes mandatory only after traversing an alternate path.
