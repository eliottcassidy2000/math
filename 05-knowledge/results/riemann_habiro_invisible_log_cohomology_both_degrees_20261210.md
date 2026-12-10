# Both degrees of the invisible Habiro log cohomology and their different Frobenius laws

Work in the explicit mixed-characteristic curved support lift of [the inverse-limit defect example](https://github.com/eliottcassidy2000/math/commit/d17e38887fee909d215c22f528131f367982c5ed). For its coefficientwise integral log de Rham complex, the kernel of reduction to all finite precisions is **the same nonzero module** in degrees one and two. Frobenius nevertheless acts differently: in degree one its fixed part is an exact exponent-dilation coinvariant; in degree two Frobenius minus the identity is invertible, even on the entire ordinary H². This is a computation of the explicit complex, not of the actual analytic Habiro chart.

## A support module and two explicit normalizations

Let \(I=\mathbb Z^2\setminus\{0\}\), and let \(S\subset\prod_I\mathbb Z_p\) be the allowed coefficient module: at each precision \(p^N\) and for each curved cut, only finitely many nonzero residues are outside the cut. This is the nonconstant additive part of the lifted ring. It is complete also for its \(p\)-adic filtration; division by a fixed power of \(p\) of coefficients known to be divisible preserves support, by increasing the tested precision. Let
\[
e(a,b)=\min(v_p(a),v_p(b)),\quad
(wq)_{a,b}=p^{e(a,b)}q_{a,b},\qquad
P=\{q\in\prod_I\mathbb Z_p:wq\in S\}.
\]
Here \(v_p(0)=+\infty\). In particular \(S\subset P\), and \(wS\subset S\).

At a nonzero exponent let \((a',b')=p^{-e}(a,b)\). The closed one-forms there are exactly the multiples of \((a',b')\), and at least one coordinate is a unit, so obtaining this normalized scalar preserves the support test. Differentials from degree zero contribute the scalars \(p^e\) times an allowed family. In degree two the image of the differential is again \(wS\): divide pointwise using one of \(a',b'\) which is a unit, sending the other coordinate to zero. These choices cannot enlarge the support modulo any precision. Thus the positive-degree cohomologies are
\[
H^1=\mathbb Z_p^2\oplus S/wS,\qquad
H^2=\mathbb Z_p\oplus S/wS.
\]
The constant summands are in the displayed log basis. No topological closure is taken in these formulas.

For either degree, the class of a coefficient family \(g\in S\) dies at every finite precision if and only if each \(g_{a,b}\) is divisible by \(p^{e(a,b)}\). Necessity follows pointwise. For sufficiency write \(g=wq\). Modulo \(p^N\) use only entries with \(e<N\), and only at entries where \(g\) is nonzero modulo \(p^N\); the resulting finite-precision coefficient family is supported inside the support of \(g\bmod p^N\). Its image is \(g\bmod p^N\), by the same unit-coordinate calculation or the normalized degree-one formula. Choosing integral lifts with exactly that support proves that these classes are also precisely the kernel of quotienting by the closure of exact forms. Indeed the lifts give exact approximants whose error is zero at level \(N\), and the converse follows by coefficient continuity. Hence in both degrees the invisible kernel is
\[
wP/wS\cong P/S.
\]
It is \(p\)-torsion-free, since division by fixed \(p\) preserves \(S\). It is nonzero in both degrees: take \(q\) to be one at \((-p^j,0)\) for \(j\ge0\) and zero elsewhere. Then \(wq\) is supported modulo every precision but \(q\) violates the negative-row condition at precision \(p\). In particular, the coefficient example in degree two is a genuine top-degree defect, not just a degree-one obstruction.

## Dilation acts differently after dividing out each exponent's valuation

Write \(\mathcal T\) for dilation of exponent families by \(p\), with zero off \(p\mathbb Z^2\). It preserves \(S\) by the original support estimates and obeys \(w\mathcal T=p\mathcal T w\). On nonconstant \(H^i\) in the normalized coefficient formula, the pullback is \(p^i\mathcal T\): a log differential gains a factor \(p\), while the normalized vector \((a',b')\) is unchanged by dilation. Therefore its action on the invisible \(P/S\) is \(p^{i-1}\mathcal T\).

In degree two, \(1-p\mathcal T\) on \(P/S\) has inverse \(\sum_{j\ge0}p^j\mathcal T^j\). The series is interpreted coefficientwise (finite at each exponent) and maps \(S\) to \(S\) because the terms vanish uniformly modulo fixed precision after finitely many indices. It maps \(P\) into \(P\) by the identity with \(w\); after multiplying by \(w\) the series is \(\sum_j p^{2j}\mathcal T^j wq\). In fact \(1-\Phi\) is invertible on all of \(H^2\): on the nonconstant presentation the two geometric series above preserve numerator and denominator, and on the constant copy it is multiplication by \(1-p^2\).

In degree one, \(1-\mathcal T\) is invertible on \(P\) itself: the unsuppressed coefficientwise series \(\sum_j\mathcal T^j\) is well defined on each nonzero exponent, and after weighting by \(w\) is \(\sum_j p^j\mathcal T^j wq\), a support-preserving series. This inverse need not preserve \(S\). Applying the difference to a fixed class gives the precise identification
\[
(P/S)^{\Phi=1}\ \cong\ S/(1-\mathcal T)S,\qquad
[q]\longmapsto[(1-\mathcal T)q].
\]
It is well defined and bijective by invertibility on \(P\). For example the single allowed negative monomial in the right side pulls back to the full ray of unit coefficients in \(P\), recovering the known fixed class. Thus the degree-one fixed defect and the degree-two absence of any fixed defect reflect the extra Frobenius factor on two-forms, not a difference in their invisible additive modules.

## The whole invisible ideal is square-zero, without a Frobenius hypothesis

The [concurrent global calculation](https://github.com/eliottcassidy2000/math/commit/f5f538aaed8fc46a0b452cb7488e6e9242d185c9) deduces that two Frobenius-fixed invisible classes have zero cup product. The same vanishing holds for **any** two degree-one invisible classes. The following support argument does not require either factor to be an eigenvector.

Take their divided families \(q,r\in P\); the corresponding closed forms have coefficients \(x q_x\) and \(y r_y\) in log coordinates at exponents \(x,y\), respectively. For \(z=x+y\ne0\), their wedge coefficient is the sum of terms
\[
\det(x,y)q_x r_y .
\]
At \(z=0\) every determinant vanishes. For \(z\ne0\), divide the determinant by \(p^{e(z)}\). This gives an integer multiple of \(p^{\max(e(x),e(y))}\): use both \(\det(x,y)=\det(x,z)\) and \(\det(x,y)=\det(z,y)\), factoring the common coordinate powers out of each determinant. Hence modulo \(p^N\) the divided wedge only uses pairs with \(e(x),e(y)<N\).

On those bounded-depth slices the unweighted \(q\) and \(r\) satisfy the curved support condition at every precision: multiply by \(p^{N-1-e}\) on the individual slices of \(wq\) or \(wr\), and divide the resulting admissible family by the fixed \(p^{N-1}\). The [curved multiplication support argument](https://github.com/eliottcassidy2000/math/commit/073af809502ff078c24e5aa2aa07e3e9b4b6d1d5) applies to the two support sets before any cancellations: each target has finitely many contributing pairs modulo \(p^N\), and only finitely many output exponents escape any prescribed cut. Inserting integral determinant weights cannot enlarge those sets. The divided wedge is therefore in \(S\), not merely \(P\). This shows that the wedge itself belongs to \(wS\), so it is exact integrally.

Degree reasons then give a square-zero ideal of all finite-precision-invisible classes in the graded cohomology ring. The ideal is **not** annihilated by all positive-degree classes: the constant class \(d\log t\) sends the invisible negative \(u\)-ray of \(H^1\) isomorphically onto that ray in \(H^2\), by the same coefficient identification.
