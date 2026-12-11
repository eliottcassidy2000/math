# All nonconstant cohomology of the curved Habiro Frobenius fibre is a boundary defect

The [logarithmic computation for the integral curved model](https://github.com/eliottcassidy2000/math/commit/d44794650a) found a Frobenius-fixed kernel hidden from finite precisions in degree one. In fact that kernel is the entire nonconstant cohomology of the untwisted Frobenius homotopy fibre. Higher-degree log defects can be large, but they do not contribute to the fibre. This statement is about the **explicit coefficient model**, not the actual analytic Habiro realization or its Tate line.

Here is the calculation in any rank \(r\). Use coefficient families \(S\subset \prod_{a\in\mathbf Z^r\setminus0}\mathbf Z_p\) satisfying the support rules of the model. The argument needs only the following features: \(S\) contains the finite-support families, is closed under multiplication coefficientwise by arbitrary integral families, is saturated under dividing a globally divisible family by a fixed power of \(p\), and is \(p\)-adically complete. The dilation \(T\) by \(p\), zero off \(p\mathbf Z^r\), must preserve \(S\). These properties hold for the stated rank-two curved lift; in other ranks the result applies to any choice of support with these properties. Let \(D\) be the ordinary coefficientwise integral log de Rham complex, with exponent-\(a\) differential wedge by \(a\). Use the cochain endomorphism \(\Phi\) given at degree \(j\) by \(p^j T\), including \(p^j\) at exponent zero. Write \(F=\operatorname{fib}(1-\Phi:D\to D)\) in cohomological conventions.

For \(a\ne0\) put \(w(a)=p^{\min_i v_p(a_i)}\). Then
\[
 H^i(F)=
 \begin{cases}
 \mathbf Z_p,&i=0,\\
 \mathbf Z_p\oplus S/(1-T)S,&i=1,\\
 0,&i\ne0,1 .
 \end{cases}
\]
The nonconstant group is invisible in **ordinary logarithmic cohomology** at every finite precision, but it need not be invisible in the **Frobenius fibre** at that precision. The two tests differ even modulo \(p\).

## Exponentwise computation

At a nonzero exponent write \(a=w(a)a'\) with \(a'\) primitive. Choose the first unit coordinate of \(a'\), and a complement to \(\mathbf Z_p a'\) using the other coordinate vectors. This splits the wedge differential into \(w(a)\) times an isomorphism from the complements in one degree to the closed summands in the next. The change-of-basis coefficients and inverse coefficients are all integral, so applying them to families preserves the support conditions. The choice is constant along exponent dilation. In degree \(i\ge1\) the nonconstant ordinary cohomology is accordingly \((S/wS)^{\binom{r-1}{i-1}}\). In degree zero it vanishes, since a nonzero exponent gives injective multiplication by \(w(a)\) on its domain.

On the numerator of \(S/wS\) the action is \(p^i T\), which makes \(1-\Phi\) invertible there by the geometric series. On the denominator \(wS\) the action is conjugate to \(p^{i-1}T\), since \(wT=pTw\). For \(i\ge2\) the geometric series also gives an inverse on the denominator, and hence \(1-\Phi\) is invertible on the quotient. For \(i=1\) the inverse on the numerator still makes the map on \(S/wS\) surjective. Its kernel is identified by the exact kernel–cokernel sequence with \(S/(1-T)S\): \(1-T\) is injective on coefficient families by following each exponent back to its first non-\(p\)-divisible address. At exponent zero the map is multiplication by \(1-p^i\), a unit for positive \(i\) and zero for \(i=0\). Finite splitting by the zero coefficient and the long exact sequence of the fibre give the claimed groups.

## Why ordinary finite precision and fibre finite precision differ

Let \(g\in S\) represent a class in \(S/(1-T)S\). In ordinary nonconstant \(H^1(D)\) the corresponding fixed class can be represented by
\[
 y=\sum_{j\ge0}p^j T^j(wg)=w\sum_{j\ge0}T^j g.
\]
The first equality converges in \(S\) and shows \((1-pT)y=wg\). Every coefficient of \(y\) is divisible by its own \(w(a)\). Modulo \(p^N\), dividing only the coefficients with \(w(a)<p^N\) and choosing zero on all zero entries gives an allowed finite-precision primitive; its support is contained in that of \(y\bmod p^N\). Thus the fixed class itself dies modulo every \(p^N\).

This does not imply that its lift to the fibre dies: degree-zero cochains also contribute to the fibre. The nonconstant \(H^1(F\bmod p^N)\) is \((S/p^NS)/(1-T)(S/p^NS)\) by the same numerator/denominator calculation, or directly by the next argument. The map from \(H^1(F)\) is ordinary reduction on \(S/(1-T)S\). Consequently **ordinary** finite-precision cohomology misses all the nonconstant fixed classes, but **fibre** finite-precision cohomology can already see them, even at \(N=1\). A negative-axis monomial in the curved model supplies such a class: any solution to \((1-T)h=g\) has the corresponding full negative ray of unit coefficients, which fails the mod-\(p\) support condition.

Indeed \(\Phi=p^jT\) on cochain degree \(j>0\), so \(1-\Phi\) is an isomorphism of the positive-degree truncation (the subcomplex in degrees at least one), integrally and modulo \(p^N\), by geometric series. Hence its homotopy fibre is acyclic on that subcomplex. Projecting to the quotient complex concentrated in degree zero induces an equivalence of the fibres. The quotient map there is precisely \(1-T\) on nonconstant coefficients, zero on constants. This proves the finite-precision description immediately, without assuming exactness of reduction on ordinary cohomology. It also gives a direct proof of the initial integral computation. Erdős's first-cell observation motivated tracking the actual remaining quotient instead of extrapolating from the vanishing interior degrees.

Thus the boundary obstruction in this model is literally the failure to solve \(h-Th=g\) with allowed coefficients. Whether an analogous quotient governs an actual analytic Artin cover remains open.
