# An elliptic obstruction to the octavic chart over Q, and its split-dyadic quadratic locus

The [fixed-field offset interval](https://github.com/eliottcassidy2000/math/blob/ebcf9c154437a1c1f8dd2f41270ede083c213844/research/octavic-adelic-image-fixed-field-dyadic-classes.md) describes the **quotient coordinate** beta. It does not imply the full marked tuple exists in the same field. For the descended [original octavic chart](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-12/src/P/M02276.lean#L216-L241), with X,Y,W in one field and
```
W=2X/(X+1)²=(Y+1)²/Y,       beta=W+2/W,
```
there are **no rational marked charts**, without any hypothesis on coefficient support or the exponent. Over a quadratic field:
- If W is rational, the only W are 4 and 1/2, both in Q(sqrt(−7)).
- If W is nonrational but beta is rational, all the marked charts are parameterized by one nonzero rational t (up to the reciprocal switches below). Their quadratic field always **splits at 2** and beta always has negative odd dyadic valuation.

These are constraints on the actual comparison chart, not a verification of the generic proof nor a classification of arbitrary quadratic beta.

## The genus-one curve and its rational points

Put U=(X−1)/(X+1), V=(Y−1)/(Y+1). Then
```
2W=1−U²,       4/W=1−V²,      (1−U²)(1−V²)=8.
```
Thus Y₀=(U²−1)V satisfies Y₀²=U⁴+6U²−7. Let x₀=2(Y₀+U²)+6 and X_E=x₀/4, Y_E=X_E U. Substitution gives
```
 E: Y_E² = X_E³−3X_E²+4X_E.
```
The map is birational on the indicated affine open. In particular x₀ cannot vanish for finite U: the identity x₀U²=((x₀−6)²+28)/4 would give 0=16.

The rational 2-isogenous curve is E': y²=x(x−1)(x+7). Use the standard rational 2-isogeny descent by x-square classes. On E the quadratic factor x²−3x+4 is everywhere positive, so the image lies in {1,2}; the point (2,2) gives class 2. On E' the possible classes divide −7. Class −7 occurs at the rational 2-torsion. Class −1 would require primitive integers u,v and an integer z satisfying
```
z²=−u⁴+6u²v²+7v⁴.
```
Opposite parities contradict squares mod 8 (right side 7), while both odd give 12 mod 16. So the image on E' is exactly {1,−7}. The product of the two image sizes is 4, giving rank zero. At the good primes 3 and 5 either curve has exactly four points; the counts follow directly by substitution in the cubics. E has a point (2,2) of order four (its double is (0,0)), and E' has full rational 2-torsion, so these exhaust their rational points. The finite E points with X_E≠0 give U=±1, excluded by W≠0. The original chart therefore has no rational point.

## Rational W over a quadratic field

The reciprocal quadratics in X and Y have discriminant squareclasses 1−2W and W(W−4), respectively. For rational W they can both split over one quadratic field only if at least one discriminant vanishes or the two nonzero classes coincide. In the latter case W(W−4)(1−2W) is a rational square, even if both classes are trivial. Substituting x=−2W and multiplying the square by 4 gives the curve z²=x(x+1)(x+8), a translate of E'. Its rational points are the three finite 2-torsion points and infinity. They give W∈{0,1/2,4}, of which zero is excluded. The zero-discriminant cases separately give W=4 or 1/2 (or zero), and the other nonzero discriminant then has class −7. This proves the claim including the degenerate reciprocal quadratic.

## Rational beta but nonrational W over a quadratic field

The nontrivial automorphism of K swaps W and 2/W, hence swaps U² and V². Replacing one sign if necessary we may arrange U^sigma=V and V^sigma=U; both switches preserve W and the chart constraints. Therefore Z=UV and S=U+V are rational and
```
9−2 beta = Z²,       S²=(Z+1)²−8.
```
Conversely, write
```
Z=(t+8/t)/2−1,       S=(t−8/t)/2,       t∈Q*.
```
Take U,V to be the roots of T²−S T+Z. Their discriminant is Delta=Z²−2Z−7. They satisfy (1−U²)(1−V²)=8. Delta cannot be a rational square or zero, by the no-rational-chart result; U,V are finite and neither is ±1. Also S≠0 (it would require t²=8), so U² is nonrational. This gives a genuine quadratic K=Q(sqrt(Delta)), every required marked chart by undoing the switches, and W=(1−U²)/2. For example t=3 gives K=Q(sqrt(−263)), and t=16 gives the real quadratic Q(sqrt(497)).

For the dyadic assertion let m=v₂(t). From Z=(t²−2t+8)/(2t) one reads
```
m≤0 : v₂(Z)=m−1;     m≥3 : v₂(Z)=2−m;
m=1 or 2 : v₂(Z)≥1 .
```
For m=1 write t=2u with u a unit; Z=(u²−u+2)/u. For m=2 write t=4u; Z=(2u²−u+1)/u. Thus v₂(Z) is never zero. When v₂(Z)≥1, write Z=2z; Delta=4z²−4z−7≡1 mod 8. When v₂(Z)<0, write 1/Z=2z; Delta/Z²=1−4z−28z²≡1 mod 8. In either case Delta is a nonzero square in Q₂, so 2 splits in K. The rational W cases give the same splitting because −7≡1 mod 8. Finally beta=(9−Z²)/2 has valuation −1 in the first case, or 2v₂(Z)−1 in the second; the rational W cases give beta=9/2 of valuation −1.

As a consequence, in **every** quadratic marked chart with rational beta and the common-exponent constraint N>1, both dyadic primes must belong to the coefficient support. Indeed at either of the split primes e=1 and the pole row of the [generic dyadic gate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/70cd0f835dd65ceb5f499af53fd1f33c1d04b4f1/sources/riemann-octavic-common-exponent-dyadic-ramification-gate.md) would otherwise require N|1. In particular the rational-beta **dyadic-unit** addresses used to maximize the open height chart do not lift to this marked chart over any quadratic field. That distinction is arithmetic, not a change in the local height formula.

## Archive links

- [Centered Fermat rail](https://github.com/eliottcassidy2000/math/blob/c2748327a33beb7870a913027506ab1356a200a3/research/fermat-centered-rail-comparison-curve-five-elliptic-factors.md) keeps several square tests on one parameter and recognizes the resulting elliptic factors. Here two reciprocal charts give a single 2-isogenous pair with exact descent.
- [Neményi joint descent](https://github.com/eliottcassidy2000/math/blob/a308e626f3ba7d92d26d5b11ea6955bc85192797/research/nemenyi-joint-airy-displacement-two-loop-certificate.md) shows that one target's return does not certify another. Here rational beta alone is a quotient return, while X and Y must lift together in one field.
- [Octavic nearest addresses](https://github.com/eliottcassidy2000/math/blob/51e3199f22c46c95b0eaa54218207edb2a691567bbdb8439c46450d0bf/research/octavic-nearest-odd-pole-address-and-golden-trace.md) fixes an exact dyadic class before using the archimedean maximum. The quadratic marked locus forces the opposite dyadic class from its extremizing sequences.
