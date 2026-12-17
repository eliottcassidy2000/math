# Skolem comparison: exact integer-root support and the actual dominant polynomial degree

**Scope.** Independent arithmetic refinements of two source gates in [reading-edition #1045](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/commit/528b2a058abeae3093c8ba2a065dc04f276dfe1b), checked against original pin 97456339. No new assertion about nondominant cancellation, no Lean rebuild, and no claim that the absolute-shtuka definition has been recovered.

## 1. Integer roots divide a named coefficient

[Original M97121.w708533](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M97121.lean#L22-L49) chooses an embedding making the leading integral coefficient at least one, then applies a complex Cauchy root bound, giving |m|≤R+1 for integer roots of polynomials of coefficient house ≤R. [M05402.w030389](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M05402.lean#L110-L124) uses m≥B+4 at R=B+1 to rule out such roots. There is a stronger integral check.

Write the nonzero polynomial P=X^e Q with Q(0)=a≠0. For every list of distinct nonzero integer roots m_i with multiplicities r_i, the product ∏(X−m_i)^r_i divides Q in O_K[X]: divide by each monic factor using synthetic division, retaining integral coefficients. Taking constant coefficients shows
```
∏ |m_i|^r_i  divides cont_Z(a),
cont_Z(a)=max{c≥1 : a/c ∈ O_K}.
```
In an integral basis this content is the gcd of the integer coordinates of a. Since a/c is a nonzero algebraic integer, its house is ≥1 by the nonzero integer norm. Hence the content is at most house(a)≤R. In particular |m|≤R, sharp for P=X−R when R is a positive integer. The source’s coefficientwise nonvanishing guard can use m≥B+2 with the same input coefficient house and no embedding search.

For [M28172.w366719's common-polynomial-zero branch](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M28172.lean#L47-L58), keep m=0 separately and take the gcd of these contents across the nonzero grouped coefficient polynomials: every nonzero common root divides that gcd, and the product bound uses the minimum multiplicity across polynomials. With a given rational field basis one can instead take the gcd over Q[X] of *all coordinate polynomials* of the grouped polynomials; it gives exactly the same common roots at rational indices, with their common multiplicities. This is not a test for cancellation when at least one grouped coefficient is nonzero. The example X(X−2)^2(X+3)(3+√2) in ℚ(√2) has first nonzero coefficient 12(3+√2) and content 12, so the simultaneous product bound is attained.

## 2. A single maximal modulus can use a polynomial lower bound

[M05402.w896591](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M05402.lean#L11-L33) bounds each evaluated polynomial by (k+1)R(m+1)^k; [the singleton branch](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M05402.lean#L262-L285) then uses the inverse house bound from w479892 to lower-bound the dominant value. The [earlier bit-length refinement](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6418d3f1148476c980498d040cc9a46edeff3a28/sources/heraclitus_project03_skolem_dominance_bitlength_replaces_factorial.md) already replaces the factorial tail and improves the norm exponent. The additional step here is to apply that norm estimate **only to the leading coefficient**, before evaluating the polynomial.

Suppose the unique largest-modulus term has degree d_*, and D is the largest degree of a remainder term (if the remainder is empty, there is no comparison). At the chosen embedding, the leading coefficient has magnitude ≥R^(−v), using any certified integral exponent v≥0 from the coefficient field, for example v=[K:Q]−1. For m≥2 and m−1≥2 R^(v+1),
```
|σP_*(m)| ≥ m^d_* [R^(−v)−R/(m−1)] ≥ (1/2)R^(−v) m^d_*.
```
The geometric series bounds every remainder polynomial by 2R m^D. Retain the source’s modulus gap e^(−1/G), and let n' count the actual remainder terms. The same strict norm comparison follows when
```
4 n' R^(v+1) · m^max(D−d_*,0) < exp(m/G).
```
Thus the exponent charged to growth in m is the nonnegative **difference of degrees**, not the comparison's total degree multiplied by a field-degree surrogate. With degree difference e>0 use the previous computable bit-length threshold Q(A,e,G) with A=4n'R^(v+1); with e=0 use m≥G·bitlength(A). Also require m≥2R^(v+1)+1 for leading-term isolation. One can take the better of this and the earlier inverse-house branch once their certified thresholds are computed. No claim of dominance improvement in the multiple-maximal-term branch: even equal leading degrees there need not prevent phase cancellation.

[Original M05302.w944950](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-03/src/P/M05302.lean#L49-L98) consumes the strict norm comparison, so the singleton substitution targets the right input to this sign step rather than changing its denominator or conjugation arguments. The general Skolem cutoffs and the source's A/C dependencies are not removed. A direct 4,800-case integer coefficient replay checked the product identity in families X(X−a)(X−b)(X+c), including repeated roots; this is a check of the elementary certificate, not a formal build.
