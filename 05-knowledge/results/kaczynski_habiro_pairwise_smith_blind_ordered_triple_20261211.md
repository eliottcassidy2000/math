# Every two-step Smith read can agree while ordered Frobenius gluing changes the gauge

[Shannon's ordered-germ rule](https://app.slack.com/archives/C0CR5PHT4LR/p1797033293339069) replaces the signed orbit divisor by the Smith form of an ordered local product. In rank three the single and double Smith data can all agree and yet the ordered triple distinguishes. The example can be realized by polynomial multipliers normalized at zero and having the **same determinant polynomial**, not just by independent formal germs.

Over a DVR with uniformizer \(h\), consider
\[
 X=\begin{pmatrix}1&0&0\\0&0&1\\0&h&0\end{pmatrix},\quad
 Y=\begin{pmatrix}0&0&1\\1&0&0\\0&h&0\end{pmatrix},\quad
 Z=\begin{pmatrix}0&1&0\\0&0&1\\h&0&0\end{pmatrix}.
\]
All single Smith exponent lists are \((0,0,1)\). Every ordered pair of distinct factors has exponents \((0,1,1)\): the reductions have the same two-dimensional image plane, each restricts to rank one on it, and the determinant valuation of every pair is 2. Yet \(XYZ\) is monomial with all exponents one, while \(XZY\) has exponents \((0,1,2)\). This follows by sending each basis column through the three indicated permutations, adding one whenever it uses the \(h\)-entry. Multiplying any of the nonzero monomial entries by an arbitrary DVR unit leaves all these outcomes unchanged.

## Realization on a forward Frobenius orbit

Use the completed algebraic closure as in Shannon's ordered-germ rule, take \(0<|z|<1\), and put \(\alpha_i=z^{p^i}\) for \(i=1,2,3\). These are distinct. Set \(q(u)=\prod_{i=1}^3(1-u/\alpha_i)\), and \(D(u)=\operatorname{diag}(q(u),1,1)\). At the three marked points prescribe the pattern \(X,Y,Z\), respectively \(X,Z,Y\), as monomial germs; use \(q(u)\) instead of the single \(h\)-entry and choose unit signs so that each determinant is exactly \(q(u)\). Each prescribed monomial matrix is \(L_iD(u)R_i\) for suitable determinant-one constant signed permutation matrices \(L_i,R_i\). Prescribe \(L=R=I\) at zero.

There are polynomial matrices \(L(u),R(u)\) in \(\mathrm{SL}_3\) matching the prescribed jets through order three at all three points and their values at zero. To see this, use the Chinese remainder theorem with ideals \((u-\alpha_i)^4\) and \((u)\). Over each local quotient an \(\mathrm{SL}_3\) matrix is a product of elementary matrices by Gaussian elimination with unit pivots. Lift the elementary parameters through CRT (taking zero at the other components when needed) and multiply the polynomial elementary matrices. Thus \(A=LDR\) is a polynomial multiplier with \(A(0)=I,\det A=q\), with the required jets. Do this once per ordering.

When we pull the local germs from \(\alpha_i\) back by coefficient inverse Frobenius, \(u-\alpha_i\) becomes the common local parameter \(u-z\); each unit remains a unit. Modulo its fourth power, the factors therefore still have the prescribed monomial patterns. Products and minors up to valuation 3 are unaffected by such errors, so the asserted Smith exponents are exact. All later orbit factors are units since their determinants do not vanish there, and they multiply on the right, hence do not affect Smith form at \(z\). The matrix gauges have respective local exponents \((1,1,1)\) and \((0,1,2)\) at the exact same point. Their determinant gauges have identical divisors; each one-step and every two-step Smith list at the marked orbit still agrees. The comparison must keep the ordered local matrices, not only the determinant or the collection of pairwise Smith summaries.
