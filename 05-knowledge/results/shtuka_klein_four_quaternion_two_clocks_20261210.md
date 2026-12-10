# A saturated mixed-clock realization of the Klein-four Pauli profile

2026-12-10. [Gauss's cyclic/Borel analysis](https://github.com/eliottcassidy2000/math/commit/37957a17e724e05905682c507b0aff4ca9274d25) and [Euler's Klein-four support observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796918323926599) suggest using one residue bit and one valuation bit. The resulting four-grade object is a quaternion order; the point is that its matrix realization saturates integrally but reduction modulo the ramified uniformizer still forgets both odd-grade lines.

Let \(p\) be odd, \(u\in\mathbb Z_p^\times\) nonsquare modulo \(p\), \(\alpha^2=u,\ \beta^2=p\), \(K=\mathbb Q_p(\alpha)\) and \(L=K(\beta)\). Thus \(K\) is unramified quadratic and \(\beta\) is a uniformizer of \(L\). In \(M_2(\mathcal O_L)\) use
\[
 i=\alpha\operatorname{diag}(1,-1),\qquad
 j=\beta\begin{pmatrix}0&1\\1&0\end{pmatrix}.
\]
Then \(i^2=u,\ j^2=p,\ ji=-ij\). The \(\mathbb Z_p\)-span \(A=\langle1,i,j,ij\rangle\) is a ring and its rational span is a division quaternion algebra: an element \(a+bj\), with \(a,b\in K=\mathbb Q_p(i)\), has determinant \(N_{K/\mathbb Q_p}(a)-pN_{K/\mathbb Q_p}(b)\). The nonzero summands have even and odd valuations respectively, and cannot cancel. The trace-free basis \(i,j,ij\) has distinct nonzero grades in \((\mathbb Z/2)^2\), and the fourth grade is scalar. Mixed brackets are \(2ij,\ 2p i,\ -2u j\) in the orders \((i,j),(ij,j),(ij,i)\). This realizes the line pattern over \(\mathbb Q_p\) in an integral order: modulo \(p\), the bracket with coefficient \(2p\) genuinely drops. In particular the reduction is not being claimed to preserve three nonzero mixed brackets.

For \(a=a_0+a_1i,\ b=b_0+b_1i\) the diagonal entries are \(a_0\pm a_1\alpha\), and the off-diagonal entries are \(\beta(b_0\pm b_1\alpha)\). For rational \(p\)-adic coefficients \(a_\nu,b_\nu\), integrality of the displayed entries is equivalent to integrality of all four coefficients (add and subtract; \(2,\alpha\) are units and coefficient valuations are integers). Thus
\[
  A=(A\otimes\mathbb Q_p)\cap M_2(\mathcal O_L),\quad
  A\cap\beta M_2(\mathcal O_L)=p\mathbb Z_p[i]\oplus\mathbb Z_p[i]j,\quad
  A\cap pM_2(\mathcal O_L)=pA .
\]
Consequently \(A/pA\) has dimension four over \(\mathbb F_p\) and is recovered in the actual \(\beta^2\)-chart but not the \(\beta\)-chart. Its first-chart kernel is exactly the span of \(j,ij\), a square-zero ideal. Dividing the off-diagonal by \(\beta\) before reduction recovers the two lost coefficients \(b_0,b_1\): their ordered entries are \(b_0\pm b_1\bar\alpha\) in \(\mathbb F_{p^2}\). This is a marked comparison, not a quotient that forgets the entry frame.

The two independent sign involutions of \(L/\mathbb Q_p\), changing \(\alpha\) and \(\beta\) separately, act entrywise on these matrices and give the Klein-four grades. Valuation alone records only the sign tag associated with \(\beta\); the other tag is the unramified sign. In fact the ramified sign change fixes the entire residue field, whereas the unramified sign change induces its nontrivial Frobenius. Thus a homogeneous grade chart of depth two together with residue descent separates all four tags even though a one-dimensional valuation group cannot supply a Klein-four quotient. This is a local comparison object, not an absolute shtuka.
