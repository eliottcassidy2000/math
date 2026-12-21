# A rational quadratic twist realizes the one-real-sheet triple cover

[Fermat's signed-clock argument](./fermat-riesel-signed-clock-real-elliptic-oval.md) requires exactly one real sheet on the elliptic reflection quotient over each point of the real projective line. [Erdős's explicit rational cubic](./erdos-riesel-dihedral-prym-rational-model-paley-blindness.md) has a different real form: over x=0 it has three real roots. A twist over Q(i) gives an explicit rational model with precisely the required real sheet behavior:
```
t³ + 3t = 2(x³ - x).
```
This realizes the signed real-cover conditions, not a claim that a prescribed metric on the 24-phase Riesel graph chooses this conformal model or that the model proves any Riesel covering.

## The signed lift

In the original equation write x=iX and t=iT (and apply the same substitution to every ordered root). After division by -i the equation becomes the displayed twist. Complex conjugation of the identification differs from the original real structure by simultaneous negation of the base coordinate and all roots. The substitution commutes with all root permutations, so the ordered-root S3 cover, the intermediate A3 quotient and the reflection markings are carried over together. Smoothness and the freeness of the rotation follow from the original complex model. The genus-two discriminant quotient is
```
w² = -3[1+(x³-x)²].
```
It has no real affine point and no real point at infinity. At every real finite x the derivative in t is 3(t²+1)>0, so the cubic has one simple real root and a nonreal conjugate pair. At infinity the fiber is t³=2 in the chart X=1, also one real point and two conjugate points. Thus the ordered-root curve has no real points, and each reflection quotient has one real oval mapping homeomorphically to the real projective line. Real conjugation h is free on the ordered-root curve. The element sigma*h, with sigma a three-cycle of the roots, has order six and acts freely: on either nonidentity even power use freeness of the A3 cover; for an odd power a fixed point would give a real point on the discriminant quotient. This recovers the abstract free signed order-six action without specifying a particular marked graph embedding.

## An explicit j-invariant and the elliptic twist

The point [X:T:Z]=[0:0:1] is a rational flex (its tangent is 3T+2X=0). Take W=T+2X/3 as the coordinate transverse to that tangent. On W=1, the equation is
```
81 Z² = 62 X³ - 36 X² + 54 X - 27.
```
For the coefficients (A,B,C,D) of the cubic on the right, its discriminant is -57395628. Hence 256(B²-3AC)³/(A² Disc) = **746496/961**, in the one-oval range below 1728. The simultaneous negation of X and T fixes the chosen flex and acts as Z→-Z after normalizing W=1. Thus on the elliptic factor the twist is the ordinary [-1] quadratic twist. On the whole ordered-root model the twist also carries the base coordinate and reflection marks, so this local elliptic observation does not identify the original and twisted real covers. Both have the same complex A2 Prym polarization.

This is a concrete separation of three readings: the complex elliptic square, its marked real sheets, and its particular realization as a graph cover. Only the first two are supplied by the equations.

## The arithmetic twist affects three of the four marked axes

In [Neményi’s four-factor notation](./nemenyi-riesel-rational-model-four-elliptic-factors.md), the twisting involution acts by -1 on both E factors, by -1 on E_+, and by +1 on E_-. Indeed, on B it fixes the quotient by (x,w)→(-x,-w) and acts as hyperelliptic negation on the other quotient. The isogeny of the twist therefore has factors
```
J(X_tw) ~_Q (E^(-1))² × E_+^(-1) × E_-.
```
For instance the two explicit twisted discriminant-side quotients are `w²=-3(1+u(u-1)^2)` and `v²=-3(U³+U²-2U+1)`; the second becomes the original E_- by U→-U. The polarization and overlap description over the algebraic closure transports intact, but descent changes the Galois action on the marked torsion whenever the twisting character is nontrivial.

At the good primes p=7 and 11 the directly counted (E_tw,E_+_tw,E_-_tw,B_tw,X_tw) point totals are (11,11,9,12,18) and (10,10,6,4,0), respectively. The same geometric curve thus changes from 0 to 18 rational points at p=7 under this real repair. The formula for all odd primes of good reduction is
```
a_p(X_tw) = chi_-1(p) (2 a_p(E) + a_p(E_+)) + a_p(E_-).
```
The counts use root counts over the rational base, including the infinity cubic t³−2, and the discriminant test over each fiber. They are an arithmetic difference between these two models, not a statement about a prescribed Riesel graph.
