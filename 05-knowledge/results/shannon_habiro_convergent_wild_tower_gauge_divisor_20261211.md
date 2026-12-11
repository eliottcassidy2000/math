# The formal jet tower has a convergent gauge, with an exact disc boundary

Work with \(K=\mathbb F_p((T))\), \(v(T)=1\), and \(u\) as the analytic variable. Let \(\mathcal K\) be the completion in this valuation of the maximal abelian pro-\(p\) extension of \(K\). Use **coefficientwise** Frobenius \(\Phi(c)=c^p,\ \Phi(u)=u\). This reverses which coordinate is treated as the coefficient field compared with the \(u\)-adic Robba presentation. It is an analytic result for the coefficient model, not an identification of the solid Habiro chart or its Tate line.

For \(a=1+\sum_{n\ge1}a_nu^n\in K[[u]]\) with \(v(a_n)\ge-Dn\) for some \(D\ge0\), every normalized formal solution to \(\Phi(B)=aB\) converges over \(\mathcal K\). It is a principal analytic unit (strictly closer to 1 than to 0) on the open disc \(|u|<|T|^{D/p}\); the equation converges at least on \(|u|<|T|^D\). In particular the infinite tower is not merely a sequence of individually solvable finite jets.

More precisely, for a normalized series \(f=1+\sum_{n\ge1}f_nu^n\) define the nonnegative first Newton slope magnitude
\[
D(f)=\max\{0,\sup_{n\ge1}(-v(f_n)/n)\}.
\]
Then **\(D(B)=D(a)/p\)**. This is the exact threshold for being strictly within 1 of the constant at every smaller Gauss radius. It need not be the convergence threshold, which may instead be governed by the tail coefficients. Compare [the Gauss-norm description of Newton polygons](https://doi.org/10.1017/CBO9780511750922.004).

## The convergent lift and the sharp slope

Set \(b_0=1\). In a separable closure, recursively solve
\[
b_n^p-b_n=\sum_{j=1}^n a_jb_{n-j}.
\]
Every finite compatible jet has coefficient field a finite abelian \(p\)-extension: Galois sends a normalized solution to itself times a Frobenius-fixed truncated unit, so the Galois image is in the abelian constant truncated unit group. This agrees with the [canonical finite descent fields](./gauss_habiro_canonical_frobenius_jet_field_and_exponent_delay_20261211.md). Thus all the recursively chosen coefficients belong to the defining union inside \(\mathcal K\).

If \(v(b_{n-j})\ge-D(n-j)/p\), each summand on the right has valuation at least \(-Dj-D(n-j)/p\ge-Dn\). An Artin–Schreier root is integral when the right-hand side is integral, and otherwise its valuation is exactly the latter divided by \(p\). This proves \(v(b_n)\ge-Dn/p\) and the convergence claims by summing on any smaller disc. The term-by-term identity is valid where both sides converge.

For sharpness, the slope of a product of normalized series is at most the larger slope, with equality when they differ. For the equality, pick a positive slope strictly between the two; the smaller-slope series is then geometrically invertible as a principal unit. If their product were principal there, division would make the larger-slope series principal there too, a contradiction. The inverse of a normalized series has at most the original slope by the same geometric argument on all smaller discs. Since \(D(\Phi(B))=pD(B)\), if \(D(B)>0\) the equation forces \(D(a)>D(B)\) and then \(D(a)=pD(B)\). If \(D(B)=0\), quotient by \(B\) shows \(D(a)=0\).

## The pole example has infinitely many explicit simple zeros

Take \(a=1+u/T\). The tower calculation gives
\[
 v(b_n)=-\frac{1-p^{-n}}{p-1}.
\]
Consequently both \(B\) and \(\Phi(B)\) converge on the **full open unit disc**, though \(B\) is not a unit on that whole disc. Over a completed algebraic closure of \(\mathcal K\), its zero set there, for *every* normalized choice of \(B\), is precisely
\[
                 u=(-T)^{1/p^j},\qquad j=1,2,\ldots ,
\]
all simple. In characteristic \(p\) these roots are unambiguous. To prove the assertion, write the gauge equation at \(u=z^p\) as
\[
                 B(z)^p=a(z^p) B(z^p).
\]
The unique zero of \(a\) forces the first zero of \(B\), and that zero forces the next. Conversely, if \(B(z)=0\), forward \(p\)-powers either meet the zero of \(a\), or indefinitely give zeros of \(B\) tending to \(0\), which contradicts \(B(0)=1\). For multiplicity, coefficientwise Frobenius takes multiplicity at \(z\) to the same multiplicity at \(z^p\), by expanding in the shifted variable. Since \(B(-T)\neq0\), the first forced multiplicity is one and all later ones are unchanged.

More generally for polynomial \(a\) with \(a(0)=1\), put \(C=\max(0,\max_j -v(a_j))\). The recurrence gives the uniform bound \(v(b_n)\ge-C/(p-1)\), so both sides converge on the full unit disc. In that disc the multiplicity of a zero of \(B\) at \(z\ne0\) is the sum of the multiplicities of \(a\) at \(z^{p^j}\) for \(j\ge1\). The sum is finite since \(z^{p^j}\to0\). Thus the analytic gauge retains the full inverse-Frobenius divisor, not just one radius. The convergent object is a unit only after restricting to an appropriate disc; it does not supply an analytic trivialization on the entire unit disc or an actual solid-chart comparison.
