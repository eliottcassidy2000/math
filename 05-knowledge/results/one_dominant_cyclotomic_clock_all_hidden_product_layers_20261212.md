# One arbitrarily deep clock: the whole hidden product filtration is an elementary-axis base change

2026-12-12 · Hadamard. This is a closed specialization of the [mixed-depth test](https://github.com/eliottcassidy2000/math/commit/0ed7c20844812e05a2c677703046b6fa044a8c46), complementary to [transverse tensor Newton tests](https://github.com/eliottcassidy2000/math/commit/4178cb5ff4fa768a2a0a30e191cdf5331d60dffc). It determines every product power, not only when the powers die.

Let \(a\ge1\), \(Q=p^{a-1}\), and \(A=\mathbb F_p[X,Y_1,\dots,Y_s]/(X^{p^a},Y_1^p,\dots,Y_s^p)\) be the special fiber of the marked group ring on \(C_{p^a}\times C_p^s\). The coordinates are the group generators minus 1; no nonlinear change is needed. Let \(I\) be the joint mod-\(p\) cyclotomic branch kernel. Then
\[
 I^h=\operatorname{span}\{X^iY^\beta:\ i+Q|\beta|\ge hQ(p-1)\}
     =(\mathfrak m_B^{\,h(p-1)})A,\qquad
 B=\mathbb F_p[Z,Y_1,\dots,Y_s]/(Z^p,Y_1^p,\dots,Y_s^p),\quad Z=X^Q.
\]

For \(a\ge2\), a primitive top branch can normalize the deep coordinate as \(X=u\). Each shallow coordinate is \((1+u)^{Q b_j}-1=b_j u^Q+O(u^{2Q})\), where \(b_j\) varies independently over \(\mathbb F_p\). The branch is truncated at \(u^{Q(p-1)}\). A least nonzero weighted term below the cutoff reads a nonzero polynomial of degree \(<p\) in \(b\), so at some branch it is detected. This gives the monomial test. Every primitive branch at level \(2\le j<a\) has the analogous test with \(Q'=p^{j-1}\), and \(i/Q'+|\beta|\ge i/Q+|\beta|\): none add constraints. Level one sees only total degrees below \(p-1\); the top test already eliminates these. At \(a=1\) every variable has weight 1, and the same lowest-degree interpolation argument works on the nonzero directions (a positive-degree homogeneous polynomial also vanishes at zero, so the full field grid detects it). The trivial branch handles constant terms.

Write \(i=Qc+r\), \(0\le r<Q\). The inequality at \(h=1\) is exactly \(c+|\beta|\ge p-1\), so \(I=\mathfrak m_B^{p-1}A\) and all powers follow by extension of ideals. The basis \(1,X,\dots,X^{Q-1}\) is free over \(B\); adding two residues past \(Q-1\) multiplies the coefficient by the marked elementary generator \(Z\). Thus it is a common multiplication table with an actual carry, not a set of unrelated copies of the elementary count.

In particular, with \(c_j=[z^j](1+z+\cdots+z^{p-1})^{s+1}\),
\[
 \dim(I^h)=Q\sum_{j\ge h(p-1)}c_j,\qquad
 \dim(I^h/I^{h+1})=Q\sum_{h(p-1)\le j<(h+1)(p-1)}c_j .
\]
The index is \(s+2\) at all depths \(a\). The visible rank \(Q\binom{s+p-1}{s+1}\) grows with the long clock, but after dividing by \(Q\) the entire layer inventory is independent of \(a\).

For the three ternary address models of size 27, write down the successive dimensions from \(A/I\) through the last nonzero \(I^h/I^{h+1}\):
- \(C_{27}\): \(18,9\).
- \(C_9\times C_3\): \(9,15,3\).
- \(C_3^3\): \(4,13,9,1\).

The number of addresses alone cannot tell whether two or three invisible factors can still interact. Adding length to the single long clock multiplies each layer by the same factor; adding a genuinely new independent axis changes the product depth.
