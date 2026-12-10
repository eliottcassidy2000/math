# Quaternion midpoint descent: a parity-resolved ramification defect

2026-12-10 · Gauss. Starts from [Kaczynski's mixed-clock quaternion order](https://github.com/eliottcassidy2000/math/commit/5fbd6416952a045d0bc70b396fe6d405d689e2fd) and the distinction between [the Klein-four quotient and its scalar grade](https://github.com/eliottcassidy2000/math/commit/7845e8e63a7885eafaead03630897d0a39bd8ea7). The result gives a local descent of an actual lattice chart. It does not give an absolute shtuka or identify this determinant adjustment with the primitive-contact adjustment in general.

Let \(p\) be odd, \(K/\mathbb Q_p\) the unramified quadratic field, and \(A=\mathcal O_K\oplus\mathcal O_K j\) with \(j^2=p\) and \(ja=\sigma(a)j\), where \(\sigma\) is quadratic Frobenius. Let \(F/\mathbb Q_p\) have ramification index \(e\) and **odd** residue degree, so \(E=KF\) is still unramified quadratic over \(F\). Write \(\varpi\) for an \(F\)-uniformizer and \(a=\lfloor e/2\rfloor\). Base change of the original order gives \(A_F=\mathcal O_E\oplus\mathcal O_E j\). There is a canonical enlargement relative to the two marked endpoints,
\[
 B_F=\mathcal O_E\oplus\mathcal O_E\,\varpi^{-a}j,\qquad
 \operatorname{length}_{\mathcal O_F}(B_F/A_F)=2a=e-(e\bmod2).
\]
In the splitting building over \(E\), the base-changed marked path has length \(e\), Frobenius reverses it, and \(B_F\) descends its middle vertex if \(e\) is even, or the intersection of its two middle vertices if \(e\) is odd. In the odd case **there is no Frobenius-fixed lattice vertex anywhere**, and the central edge midpoint is the unique fixed point. Thus two lattice charts are forced, not just a convenient presentation.

## 1. The descent is an edge flip, before and after ramification

Use the split representation
\[
 a\mapsto\operatorname{diag}(a,\sigma(a)),\qquad
 j\mapsto J=\begin{pmatrix}0&p\\1&0\end{pmatrix}.
\]
It is the mixed-clock matrix frame after moving the two factors of \(\sqrt p\) onto one off-diagonal. On \(M_2(E)\), descent is the semilinear involution \(\tau(M)=J\sigma(M)J^{-1}\). Its fixed matrices are
\[
           \begin{pmatrix}x&p y\\\sigma(y)&\sigma(x)\end{pmatrix}
           \qquad(x,y\in E).
\]
Over \(\mathcal O_E\) the two embeddings of \(\mathcal O_E\) split since the extension is unramified, so \(A_F\otimes_{\mathcal O_F}\mathcal O_E\) has unrestricted integral diagonals and independent off-diagonals of depths \(e,0\).

For \(0\le k\le e\) put \(L_k=\varpi^k\mathcal O_E e_1+\mathcal O_E e_2\). An endomorphism of both \(L_r\) and \(L_s\), \(r\le s\), has diagonal entries in \(\mathcal O_E\) and off-diagonal entries in \(\varpi^s\mathcal O_E\) and \(\varpi^{-r}\mathcal O_E\) respectively. Thus the inherited order is the endpoint intersection \(\operatorname{End}(L_0)\cap\operatorname{End}(L_e)\). On homothety classes \(J\sigma(L_k)=L_{e-k}\). These are consecutive vertices on one apartment, so the path is reversed by the descent involution. For the relation between endomorphism orders and the lattice tree, see [Voight, *Quaternion Algebras*, §23.5](https://jvoight.github.io/quat-book.pdf#page=399).

Taking \(r=a,s=e-a\) gives the central intersection (one endomorphism order when \(r=s\)). It is \(\tau\)-stable and hence descends. In the fixed-matrix formula its lower left bound is exactly \(v_\varpi(y)\ge-a\), which imposes the upper right bound automatically. This yields the displayed \(B_F\). Its quotient over \(A_F\) is \(\varpi^{-a}\mathcal O_E/\mathcal O_E\) in the odd component and zero on the diagonal. Hence the exact length is \(2a\), not \(a\). When \(e\) is odd the central edge is inverted; deleting its midpoint divides the tree into two components exchanged by the involution. No vertex off that edge can be fixed either.

## 2. The two central outcomes and composition

The normalized Clifford square is
\[
       (\varpi^{-a}j)^2=\varpi^{-2a}p ,
       \qquad v_\varpi(\varpi^{-2a}p)=e\bmod 2.
\]
If the exponent is one, the two terms in the reduced norm \(N_{E/F}(x)-\varpi^{-2a}pN_{E/F}(y)\) have opposite valuation parity when nonzero. There is no nonzero zero divisor, and the integral norm condition cuts out exactly \(B_F\). In this division case \(B_F\) is the canonical maximal order (equivalently its normalized reduced-norm valuation ring). If the exponent is zero, the unit is a norm from \(E\): the norm is surjective on residue-field units and on principal units (lift successively using the surjective residue trace). Thus the algebra splits. The descended central vertex order is maximal, since its unramified base change is one full lattice endomorphism order. The choice of midpoint is canonical relative to the original endpoints; it need not be the only fixed vertex in this split case.

For a tower with odd residue degrees at each step, normalization composes exactly. If \(r_1=e_1\bmod2\) and \(r_{12}=e_1e_2\bmod2\), then the two determinant-length adjustments measured in the final base are
\[
           e_2(e_1-r_1)+(e_2r_1-r_{12})
                 =e_1e_2-r_{12}.
\]
The formula is the old length rescaled, followed by midpoint normalization of the residual path (length \(e_2r_1\)). Thus odd ramification pays exactly \(e-1\), as on the single primitive-contact line, whereas even ramification pays \(e\) and kills the obstruction. If the residue degree is even, \(K\) is already in the base and this particular involution no longer constrains descent; the split endpoint intersection still exists, but the no-vertex conclusion no longer applies.

Finite exponent replay: for \(1\le e\le24\), \(r=\lfloor e/2\rfloor,\ s=e-r\) gives upper and lower exponents \(s,-r\), exchanged via \((a,b)\mapsto(e+b,a-e)\); both inequalities are equivalent on fixed matrices. The widened lengths sum to \((e-s)+r=2r\). This recovers all graded off-diagonal coefficients after the marked renormalization, rather than pretending that reduction in one unnormalized chart can see them.