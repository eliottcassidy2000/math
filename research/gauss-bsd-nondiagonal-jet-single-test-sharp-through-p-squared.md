# The one-matrix ordinary jet-clock test is exact through p² jets

This strengthens [Parmenides's nondiagonal logarithmic window](https://github.com/eliottcassidy2000/abstract-structures/blob/3af2a63c5c360bf7b0972a3e51f2fb01a5158ce9/abstract-concepts/bsd-nondiagonal-jet-log-period-window.md). For \(A=1+g/p^a\) on the ordinary rational t-jet algebra, let \(\Lambda\) be an arbitrary full source lattice and \(h\) the least nonnegative integer with \(X=p^h\log(A)\) integral on \(\Lambda\). If \(t\le p^2\), then the sharp decision at the upper end of the period window is
\[
     A^{p^h}\Lambda=\Lambda\quad\Longleftrightarrow\quad
     X^p\Lambda\subseteq p\Lambda .
\]
Equivalently its return period is \(p^{h+1}\) exactly when the single matrix \(X^p\) is nonzero modulo \(p\) in the actual source basis. The threshold \(p^2\) is exact: at \(p^2+1\) both implications fail for explicit full lattices at every prime. No diagonal coordinates or regularity of the lattice are used.

## A truncated divided-power inversion

Put \(Y=X^p/p\) as a rational endomorphism. For \(0\le i<t\le p^2\), write \(i=jp+r\) with \(0\le r<p\). Legendre's formula gives \(v_p(i!)=j\). Regroup the finite exponential as
\[
 \exp(X)=a_0(X)+a_1(X)Y+a_2(X)Y^2+\cdots,\qquad
 a_j(X)=\sum_{\substack{0\le r<p\\jp+r<t}}
                \frac{p^j}{(jp+r)!}X^r .
\]
The \(a_j(X)\) are integral on \(\Lambda\). If \(t\le p\), nothing beyond \(a_0\) occurs and the criterion is automatic. Otherwise \(a_1(0)=p/p!\) is a unit; nilpotence makes \(a_1(X)\) an integral unit in the ring \(\mathbb Z_p[X]\). The displayed polynomial with constant term removed and linear coefficient \(a_1(X)\) therefore has a formal inverse over \(\mathbb Z_p[X]\), obtained by solving coefficients successively. Evaluation is finite because \(Y\) and \(Z=\exp(X)-a_0(X)\) are nilpotent. It follows that \(Y\) is a polynomial in \(Z\) with integral coefficients in that ring. Thus \(Z\) is integral iff \(Y\) is. The determinant of the exponential is 1, so integrality implies equality of lattices as asserted. The period statement uses the known fact that the period is a p-power dividing \(p^{h+1}\).

## The first larger width fails in both directions

Use \(t=p^2+1\), the algebra \(\mathbb Q_p[X]/(X^{p^2+1})\), and the regular nilpotent multiplication operator denoted by the same \(X\). Set
\[
 Y=X^p/p,\qquad Z=\exp(X)-\sum_{r<p}X^r/r!.
\]
The two subrings \(\Lambda_Y=\mathbb Z_p[X,Y]\) and \(\Lambda_Z=\mathbb Z_p[X,Z]\) are full lattices: they contain the standard polynomial lattice and are spanned by finitely many products of nilpotent generators. They can be pulled back to the original rational jet model by \(X=\log A\), which is a uniformizer in its truncated rational algebra. Both give \(h=0\).

* On \(\Lambda_Y\), \(X^p/p\) acts integrally. But the coefficient of \(X^{p^2}\) in any element of \(\Lambda_Y\) has valuation at least \(-p\): the monomial \(X^iY^j\) of that degree has \(j\le p\). The exponential has coefficient \(1/(p^2)!\), of valuation \(-p-1\). Thus it does not preserve \(\Lambda_Y\).
* On \(\Lambda_Z\), \(\exp(X)\) acts integrally (and bijectively). If \(Y\) belonged to \(\Lambda_Z\), the coefficient of the bare generator \(Z\) in any integral polynomial representation of it would have to be a unit: compare degree p, where only \(Z\) and the integral monomial \(X^p\) contribute. But only this bare \(Z\) can contribute a term of valuation \(-p-1\) at degree \(p^2\). In any other monomial \(X^i Z^j\), the contributing coefficients of \(Z\) have indices below \(p^2\), and their total denominator valuation is at most \(\sum\lfloor n_i/p\rfloor\le p\). So the term at degree \(p^2\) cannot cancel, contradicting the definition of \(Y\). The one-matrix criterion fails in the other direction here.

This is a p-typical version of keeping a named carry rather than just its low-order shadow. The first true obstruction is the extra factorial digit at \(p^2\), which can either be absent from the available lattice or be built into a nonmonomial generator. It concerns ordinary arbitrary source lattices and does not identify the source or endpoint selected in Chapter 15.
