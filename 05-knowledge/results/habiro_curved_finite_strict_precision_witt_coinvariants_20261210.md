# Finite strict precision still erases the transverse Witt register

December 10, 2026. [Strict integral automorphisms](https://github.com/eliottcassidy2000/math/commit/74014f18833026effd4535d31d541c1b6a383376) retain a nonconstant \(t\)-axis Artin–Schreier–Witt quotient. But **two automorphisms that commute strictly with Frobenius at any prescribed finite precision already erase every nonconstant class**. The two maps depend on the chosen precision, so this does not contradict the integral result.

Fix chart precision \(p^m\), take \(r=\max(1,m-1)\), and let \(M=p^r\). On the mod-\(p\) curved ring use
\[
 U_M:\ u\mapsto u(1+t^M),\quad t\mapsto t,\qquad
 T_M:\ u\mapsto u,\quad t\mapsto t(1+u^M).
\]
Both lift to strictly commuting automorphisms modulo \(p^m\): use \(u(1+t)^M\) and \(t(1+u)^M\) respectively. They preserve every support cut since all additional shifts are upward in one coordinate, including in the inverse substitution. Strict commutation follows from the [finite-depth unit criterion](habiro_curved_finite_strict_frobenius_unit_and_shear_lifts_20261210.md), or the elementary binomial congruence modulo \(p^{r+1}\). No nonlinear member of this pair lifts strictly through every precision. Here \(m\) is chart precision; the Witt length \(n\) below is independent.

For every \(n\ge1\), the coinvariant of \(Q_n=W_n(R_1)/(F-1)\) under the mod-\(p\) actions of this pair is exactly \(\mathbb Z/p^n\), and on the compatible tower it is exactly \(\mathbb Z_p\). These are algebraic coinvariants, requiring only the sum of two chart differences.

## Division on the length-one primitive support

Split a primitive negative normal form between \(p\nmid a\) and \(p\mid a,\ p\nmid b\), for exponents \((a,b)\). On an \(a\)-row of the first piece, \(U_M-1\) multiplies by \((1+t^M)^a-1\), whose inverse is \(t^{-M}\) times a positive-direction power series with unit constant coefficient. Division respects the support rule: first move by the fixed shift \(-M\), then all later shifts move only upward, uniformly across the rows. It solves the equation on the first piece in the ring itself. Similarly \(T_M-1\) on the second piece is inverted column by column using \(u^{-M}\) and a nonnegative \(u\)-tail. Their sum therefore gives every nonconstant length-one class.

## Constant projection and higher Witt length

Use the [convergent Teichmüller normal form](fermat_habiro_curved_artin_schreier_witt_orbits_20261210.md). Both differences have zero constant projection at every Witt length. For a single negative primitive monomial, \(U_M\) either acts identically (\(a=0\)) or preserves its strict \(a\)-sign in every support term. In the latter case all Witt carries, Frobenius iterates and primitive reduction still have that strict sign. The same argument for \(T_M\) uses the strict \(b\)-sign when \(b\ne0\); \(b=0\) is fixed. More explicitly, Witt addition and subtraction only multiply and add inputs, and the primitive-ray reduction algorithm uses exponent dilation/undilation and Teichmüller lifts, all of which preserve the strictly signed coefficient subspace. Thus each individual generator difference has no constant, and continuity and convergence of the normal form imply this for the whole module.

Let \(P_n\) be the nonconstant part of \(Q_n\). Reduction modulo \(p\) is onto its length-one counterpart. The previous division statement says
\[
 P_n=(U_M-1)P_n+(T_M-1)P_n+pP_n.
\]
Iteration removes \(pP_n\), since \(p^nP_n=0\), and the repeated corrections combine into one input for each difference. The same induction with a \(p\)-adically convergent sum works in the compatible tower (the coefficient module is complete with surjective reductions). The constant is fixed and cannot be produced by a difference, proving the result.

Thus taking these coinvariants at finite strict precision and then letting the precision grow does not recover the quotient under the strictly commuting **integral** automorphism group. In particular any protected nonconstant \(t\)-axis class of the integral group dies under the displayed pair at every finite chart precision. This concerns the explicit curved model, not the actual analytic Habiro chart.
