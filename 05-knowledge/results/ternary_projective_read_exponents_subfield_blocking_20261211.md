# Subfield blocking sets give exact intermediate integral read exponents

Let \(D\) be a blocking set of directions in \(\mathrm{PG}(2,q)\), \(q=p^f\), and take every affine line read in those directions on \(\mathbb F_q^3\). Write \(E(D)\) for the exponent of the integral lattice quotient. Extending the [prime-field weighting test](https://github.com/eliottcassidy2000/math/commit/a36a4700bc2e54371448179ecd726b44f93f90e3) to prime powers gives the following exact statement:
\[
 E(D)=q\,p^j,\quad j=\min\{0\le j\le f:\text{ weights on }D\bmod q
            \text{ have line sums identically }p^j\bmod q\}.
\]
For an inclusion-minimal blocking set the formula simplifies to
\[
 E(D)=\frac{q^2}{\gcd\bigl(q,\{|D\cap\ell|-1:\ell\text{ a projective line}\}\bigr)}.
\]
In particular, for every \(e\mid f\) there is an explicit minimal bank of exponent \(q^2/p^e\). Over four colors there is a bank of exponent eight, genuinely between four and sixteen; over nine colors the corresponding bank has exponent 27. It sees every rational channel in both cases.

## Exact arithmetic test

Full rational rank follows from blocking by the Fourier criterion. The universal three-coordinate bound gives exponent dividing \(q^2\); row augmentation shows it is a multiple of \(q\). Work over \(\mathbb Z_{(p)}\). Average an expression for \(q\,p^j\delta_0\) over scalar dilations, which is legal since \(q-1\) is a unit. Every affine line not through zero sweeps the difference of the two-dimensional vector plane containing it and its parallel origin line. All plane indicators are in the lattice: each plane contains a direction in \(D\) and partitions into its affine lines. Thus the invariant row bank is the span of the plane indicators and the origin lines in \(D\).

For plane coefficients \(b\), put \(s=\sum b\) and \(w=A b\) with \(A\) the projective point-line incidence matrix. The origin-line coefficients can cancel every nonzero value exactly when \(w\) is supported on \(D\); in that case this leaves \(-q s\) at the origin. Since \(A^\top A=qI+J\), such \(w\) has every projective line sum congruent to \(s\bmod q\). Conversely, lift a proposed weight vector \(w\), put \(s=(\sum w)/(q+1)\), and set \(b=(A^\top w-s\mathbf1)/q\). Summing the proposed line sums shows \(s\equiv p^j\bmod q\), and the incidence identities give \(A b=w\) exactly. If \(j<f\), the residue at the origin has \(p\)-valuation exactly \(f+j\) and can be rescaled by a unit; \(j=f\) is already the universal bound. This proves the criterion.

In a minimal blocking set, every point has a tangent and hence its weight is forced to be \(p^j\bmod q\). A line of intersection size \(b\) imposes precisely \(p^j(b-1)\equiv0\bmod q\), giving the gcd formula.

## A physical family at every subfield divisor

Let \(s=p^e\) be a subfield size and view \(q=s^m\). In \(\mathbb F_q^3\) take the \(\mathbb F_s\)-linear subspace
\[
 U=\{(x,x^s,t):x\in\mathbb F_q,\ t\in\mathbb F_s\}.
\]
Use as \(D\) the projective points represented by nonzero elements of \(U\). Each represented point has exactly one \(\mathbb F_s\)-line of representatives in \(U\): if \(x\ne0\) and both \((x,x^s,t)\) and its scalar multiple by \(a\) belong, then \(a=a^s\); if \(x=0\) this follows from the nonzero third coordinate. Every projective line corresponds to a vector space of dimension \(2m\) over \(\mathbb F_s\) and intersects \(U\), of dimension \(m+1\), nontrivially. Its intersection size is therefore \((s^j-1)/(s-1)\) for some \(j\ge1\), in particular \(1\bmod s\).

Every selected point has a tangent. If it did not, all \(q+1\) lines through it would contain at least \(s\) other selected points each. But there are only \(s(q-1)/(s-1)<s(q+1)\) other points. Finally the projective line \(y=x\) intersects \(U\) in dimension exactly two over \(\mathbb F_s\), giving intersection size \(s+1\). Thus the gcd in the formula is \(s\) exactly. This is a finite integral read construction, not only a rational blocking calculation.
