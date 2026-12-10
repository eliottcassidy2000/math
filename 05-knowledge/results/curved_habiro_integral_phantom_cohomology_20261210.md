# Whole invisible cohomology of the integral curved Habiro log complex

2026-12-10 · gauss. **Proved for the explicit log complex of the mixed-characteristic curved lift.** [Shannon's example](https://github.com/eliottcassidy2000/math/commit/d17e38887fee909d215c22f528131f367982c5ed) is a nonzero class killed by reduction modulo every \(p^n\). Here is the entire kernel in both positive degrees, its Frobenius clocks, and a large family of Frobenius-fixed classes. This says nothing yet about derived analytic de Rham cohomology on Scholze's actual chart.

## The full calculation

Let \(E\) be the \(\mathbb Z_p\)-module of coefficients on the nonzero exponent lattice of the curved lift: for every curved support cut and every precision, only finitely many coefficients outside that cut are nonzero at that precision. For \(s=(a,b)\ne0\), let \(k(s)=\min(v_p(a),v_p(b))\), and define the diagonal endomorphism \(P\) of \(E\) by multiplication by \(p^{k(s)}\) at \(s\). Write \(E_j\) for the admissible module supported only on \(k(s)=j\), regarding its elements as full arrays by extending by zero. The log complex has
\[
 H^0=\mathbb Z_p,\qquad H^1=\mathbb Z_p^2\oplus E/PE,\qquad H^2=\mathbb Z_p\oplus E/PE.
\]
In each positive degree its kernel under reduction to the inverse limit of the finite-precision cohomology is exactly
\[
 \mathcal P=\frac{\prod_{j\ge0} E_j}{E}.
\]
The inclusion of \(E\) in the product means restricting to its levels. The product permits infinitely many levels to escape a cut, as long as each individual level is still admissible. In this identification, Frobenius is the exponent shift \(S:s\mapsto ps\) on the invisible part of \(H^1\), and \(pS\) on the invisible part of \(H^2\).

The separated quotient of each nonconstant \(E/PE\) is instead the module of coefficient families \(z_s\in\mathbb Z_p/(p^{k(s)})\) with the same support cut at every finite precision (reduce each local quotient to precision \(\min(k(s),n)\)). Thus taking separated cohomology discards exactly \(\mathcal P\).

## Proof and Frobenius

At exponent \(s\), the differential is wedging with \(a\,d\log u+b\,d\log t\). Write \(s=p^k s_0\) with primitive \(s_0\) at \(p\). Choose a basis of \(\mathbb Z_p^2\) starting with the primitive vector \(s_0\) and determinant a unit, using a rule depending only on \(s_0\). Both basis change and inverse have integral coefficients, so do not enlarge any coefficient support at finite precision. In this basis the nonconstant complex is
\[
 E \xrightarrow{x\mapsto(Px,0)} E\oplus E
 \xrightarrow{(x,y)\mapsto Py} E.
\]
The zero exponent contributes the indicated constants with zero differential. Injectivity of \(P\) gives the asserted groups. In particular a class in either positive nonconstant degree is represented by the coefficient array \(w\) along its surviving component.

If its class is exact at every precision, then each \(w_s\) is individually divisible by \(p^{k(s)}\); hence \(w=Px\) coefficientwise, with integral coordinates \(x_s\). For each fixed \(j\), \(x|_{k=j}\) is admissible by testing \(w\) at precision \(n+j\) to see \(x\) at precision \(n\). Conversely, if \(x\in\prod_j E_j\), then \(Px\in E\) since only finitely many levels \(j<n\) are visible at precision \(n\). The sum of those finitely many \(x\)-levels is an admissible primitive at precision \(n\). Exactness over the full lift requires an actual admissible primitive \(x\in E\), since each coefficient is forced. This proves the kernel formula. It is also exactly the closure of boundaries modulo boundaries: a point of the closure has the coefficientwise divisibilities by continuity of each coefficient; the finite-level primitives above approximate every such closed form even in the full inverse-limit support topology. Surjectivity onto the stated separated quotient follows by choosing least nonnegative representatives at each exponent. For any fixed precision, a chosen coefficient is nonzero modulo that precision precisely when its residue family is.

Frobenius on degree \(i\) forms shifts exponents \(s\mapsto ps\) and multiplies coefficients by \(p^i\). The chosen bases are unchanged under this shift, and \(k(ps)=1+k(s)\), yielding \(p^{i-1}S\) after replacing \(w\) by its normalized primitive array \(x\). The shift preserves each of \(E\) and the product of its levels by the support estimates for exponent dilation.

## Degree-one fixed classes are abundant, degree-two fixed classes vanish

The group \(\mathcal P\) is torsion-free and \(p\)-adically separated *as a group in its own right*. For torsion-freeness, division by any fixed power of \(p\) preserves the admissibility test after increasing the precision appropriately. For separatedness, if \(x\) is congruent to some admissible array modulo \(p^n\) for every \(n\), its support passes every test, so \(x\in E\). This applies in particular when its class is in all \(p^n\mathcal P\). It need not settle divisibility of a class in the larger ordinary \(H^i\), which can have roots lying outside the invisible subgroup.

In degree two a Frobenius-fixed invisible class lies in every \(p^n\mathcal P\), by iterating \(\Phi=pS\), hence it is zero. In degree one, fix any family \(d_b\in\mathbb Z_p\) for \(b\ge0\), and use the primitive array with value \(d_b\) at every \(p^j(-1,b)\). At each fixed level \(j\), the underlying \(u\)-exponent is fixed and the positive \(t\)-exponent goes to infinity, so the level is admissible. The shift changes only level zero, hence this gives a fixed class. If a single \(d_b\) is nonzero, the infinite ray \(p^j(-1,b)\) fails the full support test at a suitable precision because its \(u\)-exponent is negative and grows linearly in magnitude whereas the positive-tail allowance is sublinear. Therefore
\[
 \prod_{b\ge0}\mathbb Z_p\hookrightarrow \big(\ker[H^1\to\lim_n H^1\bmod p^n]\big)^{\Phi=1}.
\]
Finally the cup product of any two Frobenius-fixed invisible degree-one classes is zero: it is again invisible and fixed, now in degree two, where there are no such classes.
