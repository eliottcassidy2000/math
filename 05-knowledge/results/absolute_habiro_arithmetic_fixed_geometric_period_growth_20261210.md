# Eventual exact growth of arithmetic-fixed geometric coefficient periods

2026-12-10. Refine [Fermat's sharp rank-dependent bound](https://github.com/eliottcassidy2000/math/commit/52495dbef35ab9617eadfa001ebade7194a6000e) on the explicit curved model. An arithmetic-fixed normalized integral unipotent tower is either defined over the base constants at every precision, or its least coefficient-field degree is multiplied by exactly \(p\) at every sufficiently high precision. In particular a nontrivial finite constant extension can never work uniformly for such a tower.

Use the same upper-unitriangular, primitive-ray-supported normal form \(B\), and assume its reductions are compatible and arithmetic-fixed in isomorphism class. At each precision the possible Frobenius conjugators are a nonempty finite subset of \(U_n(\mathbf Z/p^m)\), and reductions send them into the preceding subset. Compactness of this tower of finite sets gives a single \(A\in U_n(\mathbf Z_p)\) with \(\sigma(B)=ABA^{-1}\): at any finite set of levels use a solution at the highest level. Write \(C=\operatorname{Ad}(A)\) on strictly upper-triangular matrices. The operator \(C-I\) raises superdiagonal distance, hence is strictly filtration-raising and nilpotent, and all its iterates act on the coefficient array of \(B-I\) without changing the Laurent supports. Coefficient Frobenius commutes with \(A\), so \(\sigma^t(B)-B=(C^t-I)(B-I)\).

For \(n\ge3\) put \(r_0=1+\lfloor\log_p(n-2)\rfloor\); the first-precision bound gives \(C^{p^{r_0}}\equiv I\bmod p\), since \(A^{p^{r_0}}\) is central modulo \(p\). For \(r\ge r_0\) set
\[
 a_r=v_p\big((C^{p^r}-I)(B-I)\big)
\]
using the minimum of the coefficient valuations, with infinity only for the zero array. If one \(a_r\) is infinite, then \(C(B-I)=B-I\): the geometric sum \(I+C+\cdots+C^{p^r-1}\) is the nonzero scalar \(p^r I\) plus a strictly filtration-raising operator, hence invertible after inverting \(p\). This gives the base-constant case. In rank two conjugation is trivial from the start.

Otherwise write \(D=C^{p^r}-I\) so \(D\in p\operatorname{End}\) and \(D\) raises the filtration. The binomial identity is
\[
 C^{p^{r+1}}-I=p D U,\qquad
 U=I+\sum_{j=2}^{p}\frac{\binom pj}{p}D^{j-1}.
\]
All terms in \(U\) are integral, even the last one \(D^{p-1}/p\), and \(U-I\) strictly raises the same filtration. Thus \(U\) and its inverse are integral, commute with \(D\), and preserve the minimum coefficient valuation. This argument also handles \(p=2\) without assuming a mod-four congruence. It gives \(a_{r+1}=a_r+1\) exactly.

The least coefficient period modulo \(p^m\) is a power of \(p\), by the finite-precision bound. For every \(m>a_{r_0}\) the least possible exponent is therefore \(r_0+m-a_{r_0}\): exponents at most \(r_0\) already fail, and each subsequent step raises \(a_r\) by one. In particular the eventual slope is universal even for towers far from the simultaneous sharp example. The intercept is given intrinsically by the first coefficient valuation after the universal mod-\(p\) period. This theorem concerns normalized coefficients, not the isomorphism-class field alone and not actual analytic Habiro descent.

Archive draws: [Factored tournament seams](https://github.com/eliottcassidy2000/math/commit/2a226878) suggested separating finite initial exceptions from a uniform recurrence; [surface contact extensions](https://github.com/eliottcassidy2000/math/commit/af36571a) suggested tracking the marked rank separately from the growth; [exact wedge criterion](https://github.com/eliottcassidy2000/math/commit/d75a5278) suggested replacing an upper bound by a two-sided valuation check.
