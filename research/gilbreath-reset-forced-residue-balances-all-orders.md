# Forced residue balances of optimal geometric reset collisions, at all orders

Use reciprocal widths with signed coefficient polynomial P∈Z[X], normalized to have nonzero constant coefficient; equal histogram mass means P(1)=0. Matching q reset coefficients means the rational reciprocal ratio A/B>1 is a root of multiplicity at least q. Let M_q be the least mass on either side. The [shortest-path table through nine coefficients](https://github.com/eliottcassidy2000/math/blob/9bc9378d016607cb994c92fe0e13d26e1e900397/research/gilbreath-geometric-reset-histograms-four-through-nine-coefficients.md) found separate parity and mod-three balances for its minima. The following removes the order cutoff.

1. **Every minimizer is dyadic at every q≥2.** Each minimum balances even and odd exponents separately.
2. **Every minimum for q≥4 balances all three exponent classes modulo three separately.**
3. By the [asymptotic bound of 2.2](https://github.com/eliottcassidy2000/math/blob/74a8db455b09cac348aca7bcb33be210508ebeba/research/gilbreath-geometric-histogram-asymptotic-cyclotomic-growth-bound.md), all sufficiently high minimum histograms balance each class separately modulo **4, 5 and 7** as well. Separate balance in these moduli does not assert balance modulo their product.

These are abstract histogram statements, not a legal-prime-tape construction.

## All orders: select the ratio first

The dyadic witness (1−X²)(X−2)^q has mass **strictly below 3^q** for q≥2: the coefficients of (X−2)^q alternate; subtracting its two-place shift gives strict cancellation where the same signs overlap, and the `ℓ¹` bound without cancellation is 2·3^q. Since the primitive factor (BX−A)^q divides P, A^q divides its nonzero constant coefficient, whose magnitude is at most the mass. Thus at a minimum A<3, forcing A/B=2. This argument needs no enumeration and no asymptotic bound.

## A reusable cyclotomic norm gate

Write P=(X−1)(X−2)^qQ with Q∈Z[X]. At a primitive mth root ζ, if P(ζ)≠0 then Q(ζ) is a nonzero algebraic integer. Hence
```
Φ_m(1) Φ_m(2)^q ≤ |Norm P(ζ)| ≤ (2 M_q)^φ(m).
```
For the left inequality take magnitudes of norms; the right follows from the coefficient `ℓ¹` norm at every conjugate. A strict reverse inequality therefore forces Φ_m|P. At m=2 this gives the parity claim immediately from M_q<3^q.

For m=3, the required inequality is (2M_q)^2<3·7^q. Through q=9 use the checked upper witnesses; at q=10 and 11 multiply the q=8 witness by those at q=2 and 3 respectively. A product of signed balanced polynomials has mass at most twice the product of their masses, since its `ℓ¹` norm is submultiplicative. The base masses for q=4,…,11 are bounded above by
```
40, 96, 188, 430, 861, 2216, 12054, 30996 .
```
Every number in this block satisfies the strict inequality. Multiplication by the q=8 witness raises order by at least eight and multiplies the squared `ℓ¹` norm by at most 1722², which is **less than 7⁸**. This propagates the inequality to every q≥4. Together with P(1)=0, Φ₃|P means X³−1|P, giving the literal balance of the three named residue classes.

For m=4,5,7 the positive norm bases Φ_m(2) are 5,31,127, with Φ_m(2)^(1/φ(m)) strictly above 2.2 in all three cases. Therefore the growth-rate upper bound forces all three gates eventually, simultaneously. The other factors of X⁴−1 already hold; X⁵−1 and X⁷−1 each only need the mass factor X−1 in addition. The conclusion is a root-of-unity constraint on all high-order optima, not just a useful choice of factors in a construction.

This parallels the [cyclotomic Fano orbit defect](https://github.com/eliottcassidy2000/math/blob/36e10545fb362cc8c840284c49346b23cd5c66ea/research/septenary39-cyclotomic-orbit-defect-and-marked-distance.md), where a small marked obstruction survives a prime-order quotient, and the [near-capacity guard witness](https://github.com/eliottcassidy2000/math/blob/8a5014cf29a58fe758923ffaa06010b5b5430fdb/research/gilbreath-hub-near-capacity-physical-word-gluing.md), where coarser counts do not automatically transfer to actual tapes. Here balance in a residue class is forced by an integer norm, not inferred from a numerical fit.
