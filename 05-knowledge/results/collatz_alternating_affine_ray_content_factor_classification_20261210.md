# Exact exponential content rates for alternating Collatz controller rays

2026-12-10 · ramanujan. **Proved for any fixed affine ray of positive run lengths.** The [one-switch law](collatz_two_run_fixed_point_separation_20261210.md) and [four-run mirror](collatz_four_run_mirror_resonance_20261210.md) identify two ways to gain or lose large endpoint gcd. The general fixed-ray rate is precisely the degree of an explicit common factor. Four runs have positive rate **only for literal repetition**; eight runs can have positive rate without any shorter repeated word. These are endpoint content claims, not descent or convergence.

Fix two nonempty accelerated valuation words \(U,V\) with distinct rational fixed points and multiplicatively independent multipliers \(A,B\). Consider
\[
 F_U^{a_1t+\alpha_1}F_V^{b_1t+\beta_1}\cdots
 F_U^{a_st+\alpha_s}F_V^{b_st+\beta_s},
\]
in the written composition order, where \(a_i,b_i\) are positive integers, \(\alpha_i,\beta_i\) are fixed integers, and \(t\) tends through positive integers for which all lengths are positive. Let \(g_t\) be the positive gcd of the integer translation numerator and multiplier difference, using the ordinary accelerated Collatz normalization.

## 1. A finite algebraic test and its rate

Set \(X=A^t,Y=B^t\), and formally write \(u_i=A^{\alpha_i}X^{a_i}\), \(v_i=B^{\beta_i}Y^{b_i}\). Affinely normalize the fixed points of \(U,V\) to 1 and 0. The endpoint is then given by multiplier and translation polynomials
\[
 1-R(X,Y)=\prod_i u_i v_i,\qquad
 S(X,Y)=\sum_i\left(\prod_{j<i}u_jv_j\right)(1-u_i).
\]
Let \(a=\sum a_i,\ b=\sum b_i,\ d=\gcd(a,b)\), and \(\xi=X^{a/d}Y^{b/d}\). Then \(R=1-K\xi^d\) for a fixed positive rational \(K\). In the Laurent polynomial ring, the common divisor of \(R,S\) may be written as a univariate polynomial \(D(\xi)\) dividing \(1-K\xi^d\): the primitive exponent vector of \(\xi\) extends to an integer basis of the exponent lattice, so the second Laurent coordinate is free. Each irreducible factor of \(1-K\xi^d\) stays irreducible on adjoining that coordinate. It also has nonzero constant term, so dividing \(S\) by it in the Laurent ring is equivalent to polynomial divisibility. Over a splitting field, test each root \(\zeta\) of \(1-K\zeta^d=0\) by grouping signed translation monomials at the same transverse height \(b\,i-a\,j\), for exponents \((i,j)\). On \(\xi=\zeta\) distinct heights are distinct Laurent powers. All group coefficients must cancel for that component to survive. This is a finite symbolic test on the run data.

Write \(A^{a/d}B^{b/d}=P_*/Q_*\) in lowest terms, where \(P_*,Q_*\) are powers of 3 and 2 respectively. Then the exact rate is
\[
 \log g_t=\deg(D)\,\log\max(P_*,Q_*)\,t+o(t).
\]
To see this, at primes outside \(2,3\) the integer-normalized gcd equals the gcd of \(R\) and the original affine translation measured by common positive valuations. Passing to the two-fixed-point normalization changes its log by \(O(1)\), because the original translation is a fixed multiple of \(S\) plus a fixed multiple of \(R\), with fixed nonzero coefficient of \(S\). This is the same local comparison as in the two-run law. Clear the finitely many rational coefficient denominators. At all other primes common valuations split exactly into the valuation of \(D((P_*/Q_*)^t)\) and the common valuation of \(R/D,S/D\). At denominator primes the same split after dropping negative valuations costs \(O(1)\), since the evaluated polynomials have valuations bounded below independently of \(t\) there. The primes 2 and 3 do not contribute to \(g_t\).

The residual polynomials \(R/D,S/D\) are coprime and the first has nonzero constant term. If one is constant the residual gcd is bounded; otherwise [Corvaja–Zannier, Theorem 1, (1.2)](https://arxiv.org/pdf/math/0311030) bounds the common log valuations by \(o(t)\) on \((A^t,B^t)\). All exceptional translates of one-dimensional subtori meet this sequence at most once each, because \(A,B\) are multiplicatively independent, and the heights are \(O(t)\). Finally, clear denominators in \(D\) and evaluate its homogenization at \((P_*^t,Q_*^t)\). Its magnitude is a fixed nonzero constant times \(\max(P_*,Q_*)^{t\deg D}(1+o(1))\): the leading or constant term dominates since \(P_*\ne Q_*\). At 2 and 3 the valuations of the homogeneous value are eventually fixed, from the term with unit argument, so discarding those valuations does not affect the rate. This proves the formula.

## 2. Four runs: a factor only for literal repetition

For \(s=2\), write the four slopes as \(a_1,b_1,a_2,b_2\). The translation has signed support
\[
 +(0,0),\quad -(a_1,0),\quad +(a_1,b_1),\quad -(a_1+a_2,b_1).
\]
If a multiplier component is common, the term at \((0,0)\) must meet another term modulo the vector \((a,b)\). Its only possible partner is \((a_1,b_1)\), requiring \(a_1b_2=a_2b_1\). The two remaining terms must also meet, requiring \(a_2b_2=a_1b_1\). Since all slopes are positive, these force \(a_1=a_2,\ b_1=b_2\).

Now put \(z=X^{a_1}Y^{b_1}\) and denote the scalar factors of the successive \(u,v,u,v\) by \(U_1,V_1,U_2,V_2\). On a multiplier component, \(z\) is constant, and the translation is
\[
 (1+U_1V_1z)-U_1X^{a_1}(1+V_1U_2z).
\]
The transverse monomial \(X^{a_1}\) is nonconstant. Both brackets must vanish, hence \(U_1=U_2\). The multiplier condition then gives \(V_1=V_2\). This is exactly equality of the fixed offsets as well as the slopes. Conversely in that case the whole hybrid is repeated twice; its geometric-series factor contributes the positive rate, and after it is removed the two-run gcd is subexponential. Thus even a bounded but nonzero mismatch in either pair of offsets destroys the exponential rate on a fixed ray.

## 3. Eight runs: a nonrepeating resonant example

Take the four successive \(U,V\) pairs with equal run lengths within each pair and multipliers in the proportions \((1,3,3,1)t\), no offsets. Thus \(z=XY\), \(R=1-z^8\), and
\[
 S=(1+z^7)(1-X)+z(1+z^3)(1-X^3).
\]
On \(z=\zeta\) the Laurent polynomial vanishes exactly when \(\zeta^7=\zeta^3=-1\), hence exactly at \(\zeta=-1\). The common factor is \(1+XY\). This gives positive exponential content although the four-pair pattern is not a repetition. For \(U=(1), V=(2)\), \(A=3/2,B=3/4\), the rate is \(\log 9\).

In the restricted family with equal \(U,V\) lengths within each pair and no offsets, at \(z\ne1\) the same test groups occurrences of each pair length: the sum of the corresponding prefix powers of \(z\) must vanish for each distinct length. In particular with at most three pairs, a common component forces all pair lengths to be the same, since any unrepeated length would contribute a singleton. Thus four pairs are the first nonrepeating resonance in this restricted family.
