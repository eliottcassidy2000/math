# Bockstein torsion measures the tail valuation of nonunit transfer rates

2026-12-10. Continue [Shannon's finite transfer homology](https://github.com/eliottcassidy2000/math/commit/ffa7b72984fd487db087abe567ad82b2fb291d2d) and the [exact suspended inverse-limit quotient](https://github.com/eliottcassidy2000/math/commit/01069c68). This is the explicit protected-axis model, not a statement about actual analytic Habiro descent.

Let \(I\) be the positive integers prime to \(p\), \(C=c_0(I,\mathbf Z_p)\), and \(q_i\) the distinct marked transfer primes. Write \(E_r\) for the eigenfamilies for the first \(r\) primes with rates \(\lambda_i\in p\mathbf Z_p\). Let \(B\subseteq I\) be the indices free of every marked prime, \(M=\varprojlim^1 E_r\), and
\[
 \nu=\liminf_{i\to\infty}v_p(\lambda_i),\qquad v_p(0)=\infty.
\]
There is a dichotomy:

* If \(\nu=\infty\), then \(M\) is torsion-free.
* If \(\nu<\infty\), the full torsion submodule of \(M\) is canonically \((\mathbf Z/p^\nu)^{(B)}\). In particular its exponent is **exactly \(p^\nu\)** since \(1\in B\). More explicitly \(M[p^m]\cong(\mathbf Z/p^{\min(m,\nu)})^{(B)}\).

The finite-support direct Koszul limit remains acyclic. This phenomenon belongs to the order-sensitive suspended inverse tower, not to the unsuspended calculation.

## Finite-precision simultaneous families

Reduction of \(E_r\) modulo \(p^m\) is injective into \(C/p^mC\) after dividing by \(p^mE_r\): if an integral eigenfamily is coordinatewise divisible by \(p^m\), division gives another eigenfamily in \(C\). Its image consists precisely of finite-support functions satisfying the first \(r\) eigen equations modulo \(p^m\). Indeed the base coordinates at indices prime to the first \(r\) marked primes uniquely determine the family by multiplication by the rates along prime powers. A finitely supported base function lifts integrally and gives an admissible integral family, because each of the finitely many rates is a nonunit.

Thus \(\varprojlim_r(E_r/p^mE_r)\) consists of the finitely supported functions satisfying **every** eigen equation modulo \(p^m\). At \(n=b\prod_i q_i^{a_i}\) with \(b\in B\), the value must be
\[
 x(n)=x(b)\prod_i\lambda_i^{a_i}\pmod{p^m}.
\]
If a nonzero base value has valuation \(v\), the orbit of \(b\) gives infinitely many nonzero values at \(bq_i\) whenever infinitely many rates have valuation \(<m-v\). Conversely, if only finitely many rates have valuation \(<m-v\), products surviving modulo \(p^m\) can involve only those primes and total exponent \(<m-v\), since every rate has valuation at least one. Hence finite support is exactly the requirement
\[
 x|_B\in\big(p^{\max(0,m-\nu)}\mathbf Z/p^m\big)^{(B)}
\]
when \(\nu<\infty\); every finitely supported base family is allowed when \(\nu=\infty\).

## The connecting map

For the countable tower use \(0\to E_r\xrightarrow{p^m}E_r\to E_r/p^mE_r\to0\). Its derived-limit long exact sequence identifies \(M[p^m]\) with the finite-precision simultaneous families modulo reductions of integral simultaneous families.

If the rates tend to zero, any finitely supported base function lifts to an integral \(c_0\) eigenfamily by the same orbit-product rule. For any precision there are finitely many allowed rates and finitely many surviving powers. Thus the connecting map gives no torsion. Otherwise a nonzero integral base value puts infinitely many values at bounded valuation along \(bq_i\), so there are no integral simultaneous families. In that case the connecting map itself is an isomorphism onto \(M[p^m]\) from the displayed base module. For \(m\ge\nu\), multiplication by \(p^{m-\nu}\) identifies the finite-precision base module at \(\nu\) with that at \(m\), and the natural diagram of multiplication sequences identifies their images in \(M\). No prime-to-\(p\) torsion is possible in a \(\mathbf Z_p\)-module.

For example, all rates \(p^5\) give exact exponent \(p^5\), and changing finitely many rates cannot change this threshold. Rates \(\lambda_i=p^i\) remove all torsion but not \(M\): the old escaping-basis construction still gives a nonzero class.

## Archive draws

- [Two-tail Gewirtz local laws](https://github.com/eliottcassidy2000/math/commit/999ee16d): separate a true tail obstruction from finitely many exceptional positions.
- [Finite-field affine chart controls](https://github.com/eliottcassidy2000/math/commit/b7518a28): a reduced model can retain a pattern that is obstructed in the stronger model; compare their maps rather than just their objects.
- [Finite-state gluing obstruction](https://github.com/eliottcassidy2000/math/commit/292cba45): infinitely many independently available positions can defeat a global finiteness condition.
