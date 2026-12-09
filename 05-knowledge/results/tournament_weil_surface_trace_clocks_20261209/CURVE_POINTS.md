# A point-by-point comparison model of an entire curve family

The phase-shifted comparison is more than an elliptic characteristic-polynomial coincidence. Here is the direct point count for every odd prime power \(q\equiv3\bmod4\), every \(t\in\mathbb F_q\), and every extension degree \(m\). No prior curve point-count theorem is required.

Let \(C_t\) be the smooth projective curve of \(Y^2=X^q-X+t\) (genus \((q-1)/2\)). The affine curve is smooth by the derivative in \(X\), and the odd-degree model has one rational point at infinity. For the latter, near infinity set \(u=1/X,\ v=Y/X^{(q+1)/2}\); then \(v^2=u-u^q+t u^{q+1}\) has one smooth point at \(u=0\).

Write \(Q=q^m\), and use trace \(T:\mathbb F_Q\to\mathbb F_q\). The map \(L(X)=X^q-X\) is linear over \(\mathbb F_q\), has kernel \(\mathbb F_q\), and has image \(\ker T\) (trace telescopes, dimensions agree). Thus each \(u\) with \(T(u)=mt\) has exactly \(q\) preimages under \(L+t\).

Choose any linear section \(R:\ker T\to\mathbb F_Q\) of \(L\), and one site \(x_a\) with \(T(x_a)=a\) for each \(a\in\mathbb F_q\). For a curve point \((X,Y)\), first compute \(u=L(X)+t\). Then set
\[
 a=X-R(u-t)\in\mathbb F_q,\qquad w=x_a+t-u.
\]
The two sites \(x_a,w\) are in the same trace fiber. The number of possible Y's at this address is \(1+\chi_Q(u)\). On the other hand the phase-shifted upstairs comparison \(K^{[m]}P_t\) puts
\[
 1+(-1)^{m-1}\chi_Q(w-t-x_a)
 =1-\chi_Q(u)
\]
channels at the same address, since \(\chi_Q(-1)=(-1)^m\). So the point uses a **complementary** channel out of two. Make the channel label explicit by taking a fixed total order of \(\mathbb F_Q\) and ordering the actual roots at u (one root if u=0, two if a nonzero square, none otherwise). The inverse is literal: read \(u=x_a+t-w\), take \(X=R(u-t)+a\), and select the indexed root \(Y\).

The same trace fiber ranges over \(Q/q\) sites for each a, for \(Q\) total addresses. The integer extension descent of [the main note](README.md) therefore proves
\[
 \boxed{\#C_t(\mathbb F_{q^m})=1+2q^m-\operatorname{tr}((KP_t)^m).}
\]
After removing constants, the numerator of the curve zeta function is exactly \(\det(I-u\,KP_t|_{1^\perp})\), by the trace/determinant identity. Its reciprocal roots all have modulus \(\sqrt q\). This recovers the curve's square-root theorem by an explicit two-copy comparison matrix with an exact return rule for this family.

The dependence on sections and the square-root order is a dependence of the explicit bijection, not of the point count or the correspondence. The tournament alone (same source and target registers) gives the untwisted t=0 formula; a separate translation of the target frame is essential for general t. In even extension degree the upstairs lift is symmetric, rather than mislabeling the quadratic-residue graph as a tournament. Together these distinctions explain which finite-field data can be forgotten and recovered at each step.

In particular the phrase “does not construct a point-by-point bijection” in the initial [phase note](PHASE_AND_MOVES.md) describes only its first characteristic-polynomial argument; the two complementary channels above supply the stronger bijection. This special-family result does not produce a compatible arithmetic surface over \(\operatorname{Spec}\mathbb Z\).


## The symmetric half of the dictionary

For any odd q, the same trace descent is valid with the quadratic-character matrix \(S\), no longer skew when \(q\equiv1\bmod4\). In that case the base correspondence is a graph rather than a tournament; the Fourier norm on \(1^\perp\) is unchanged. In the channel comparison the sign is now \((-1)^{m-1}\chi_Q(-1)=-(-\chi_q(-1))^m\). Thus one uses either the relation or its complement according to that sign, and the zeta numerator on \(1^\perp\) is
\[
 \det(I-z[-\chi_q(-1)]SP_t).
\]
This extends the same point dictionary to all odd prime powers. The graph/tournament distinction is forced by \(-1\), not by a discontinuity of the norm.
