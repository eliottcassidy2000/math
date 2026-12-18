# The binary off-center gap ends exactly at extension degree divisible by the cutoff exponent

Let r=5 or any prime r≥11, L=2^r, and let K=F_(2^b). For the [off-center mark](https://github.com/eliottcassidy2000/math/blob/f1fae3168d1fa48d7507125feaa2417efb24602d/research/heraclitus-witt-binary-offcenter-exact-frobenius-gap.md) x^(L−3)y^(L−8) in K[x,y]/(x^L,y^L), the exact quotient dimension is
```
(L−1)(L−8)  if r divides b,
(L−2)(L−7)  otherwise.
```
At cutoff 32 this sharpens 744 versus 750 to a full field-of-definition test. In particular F₄, F₈, and F₁₆ all still cost 750. No smaller extension than F₃₂ attains 744.

## Reduction to marked nine-point sets

As in the original off-center note, a strict saving below the box requires a homogeneous dual factor g of degree nine with nonzero x²y⁷ coefficient, dividing a nonzero degree-one relation
```
x^L(Ax+By) + y^L(Cx+Dy).
```
The saving, if present, must be the full six (the smallest two complete-intersection degrees differ by one from the box test). The singular coefficient-matrix case does not work over any of the finite fields: its factor is a pure ninth power or ℓ⁸ℓ′, which has zero x²y⁷ coefficient. The nonsingular case has distinct projective roots satisfying Φ^r(z)=G(z), with Φ the binary Frobenius and G a Möbius map over K. A degree-nine factor requires a K-stable set of nine roots.

## Twisted iteration bounds all small orbits at once

Suppose r does not divide b, so gcd(r,b)=1. Each root z in this nine-set has orbit length d≤9 under Φ^b. Call the root small when gcd(d,r)=1. By iterating the equation Φ^r(z)=G(z) exactly b times, with Frobenius applied to the coefficients at each step, obtain Φ^(rb)(z)=M(z) for a single M over K. The operator M commutes with Φ^b. Choose a single integer u inverse to r modulo the least common multiple of the small orbit lengths. Then Φ^b(z)=M^u(z) on *every* small root.

Choose integers j,k with jr+kb=1. Iterated Φ^(jr) agrees on the whole root set with one Möbius map G_j over K. This holds also for negative j, using Φ^(−r)(z)=(G^(−r))^(−1)(z), where the superscript on the outer G denotes coefficient Frobenius until the final inversion. The small-root subset is stable under Φ^b. Hence on all small roots
```
Φ(z) = G_j(M^(uk)(z)).
```
The graph equation for a single binary Frobenius and a Möbius map has at most three projective solutions, by the nonzero homogeneous cubic obtained on clearing the denominator. Thus the nine-set contains at most three small roots. When r≥11 all its roots would be small. When r=5, the only non-small orbit that fits is one of length five, leaving at least four small roots. Neither case works. This is the extension of the [rough-depth twisted argument](https://github.com/eliottcassidy2000/math/blob/8608fd030f13fe323c05c8c523fb9f52494959e1/research/witt-corner-sharp-field-extensions-rough-depths.md) that deals with the exceptional depth five, rather than requiring every available orbit length to be coprime to r.

## Attainment

If r divides b, use g(X,1) with nine distinct roots in F_(2^r), hence a divisor of X^L−X. Choose the roots so their seventh elementary symmetric coefficient is nonzero. This is always possible from any set of at least ten points: if e_7 vanished for every nine-subset, comparing two replacements would force e_6 to vanish for every eight-subset, and iteration would contradict e_0=1. Homogenization supplies a marked divisor of x^Ly−xy^L. At r=5, over F₂[α]/(α⁵+α²+1), one may use roots encoded by binary integers 0,…,8; the coefficients in ascending order are [0,22,4,7,3,31,0,0,8,1], so the marked coefficient is 4. This was independently checked against all 6, 60, 504 and 4080 nonsingular PGL₂ matrices over the first four extension fields. Neither the rank argument nor the construction preserves a full coefficient table or identifies the Lean frame.

The [older CM half-period-twin archive](https://github.com/eliottcassidy2000/math/blob/524379c0edc99b1b49789151efeb1ed10d3931db/05-knowledge/results/halfperiod_twin_classes_cm_log_law_20261018.md) similarly separates a relation on small orbits from unrestricted period identification. Here the common inverse modulo the actual orbit lengths is what makes the three-root obstruction apply simultaneously.
