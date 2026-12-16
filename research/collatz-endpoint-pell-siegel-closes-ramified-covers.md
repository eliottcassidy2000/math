# Siegel closes the ramified-cover escape for the endpoint Pell repeats

Fix a positive rational nonsquare D and the minus endpoint clock
```
Y : X²−DU²=803149.
```
The [all-multiplication-cover obstruction](https://github.com/eliottcassidy2000/math/blob/6a1653f23d6b5df01d6da1f1d455deac067bed99/research/collatz-endpoint-pell-all-multiplication-cover-obstruction.md) proves that at phase 7544 or 7708 any admissible noncentral repeat has one simple branch divisor after pullback by any multiplication cover of Y. The apparent remaining option was a cover ramified at a finite branch. In fact it cannot retain infinitely many rational lifts of integral endpoint-clock points.

More precisely, let C be a fixed geometrically integral Q-curve with a nonconstant map to Y wherever defined. If infinitely many rational points of C map to S-integral points of Y for any fixed finite S, then the restriction over the affine clock of its smooth projective normalization is, after choosing rational origins, a **multiplication cover of the same norm-one torus**. In particular the map has no affine branch points. The same holds componentwise for any finite list of algebraic constructions.

## Geometry forced by the integral lifts

Let X be the smooth projective curve with the function field of C. The nonconstant map to the projective Pell conic extends and is finite. Remove from X precisely the preimages of the two geometric points at infinity; call the resulting affine curve X°. Its map to Y is finite. Every affine coordinate of a finite Q-model is integral over the coordinate ring of Y; after enlarging S to clear the finitely many constant denominators in those monic equations, rational points lying over S-integral clock points are S-integral on X°. This uses the fact that the S-integers of Q are integrally closed. Finite singular exceptions in the original model do not affect the infinite set.

By [Siegel’s theorem on affine curves, in Corvaja–Zannier’s Annals paper](https://annals.math.princeton.edu/wp-content/uploads/annals-v160-n2-p09.pdf), infinitely many such points require genus zero and at most two missing geometric points. There must already be a point above each of the two target points at infinity. Thus there is exactly one above each and each has ramification index n, the degree of the map. Riemann–Hurwitz reads `−2=−2n+Σ(e_P−1)`; the two points at infinity supply exactly 2n−2. There is no remaining ramification at any finite point.

Over the algebraic closure the map is t↦tⁿ on the punctured projective line, after normalizing a rational lift and its image to t=1. The two punctures on source and target have the same Galois action (each source puncture is the unique preimage of its partner). Thus the t-coordinate on both sides has the same descent: fixing the punctures fixes t, and swapping them sends t to 1/t. With the rational origins this identifies both opens with the norm-one torus for Q(√D)/Q and identifies the map with its multiplication map. Choosing the other orientation only replaces t by its inverse.

## Integral output factors cannot hide poles

Suppose fixed rational functions f,g on C give the two positive integer factors of a chosen noncentral repeat, with fg equal to that product pulled back, along infinitely many of the clock points. Remove their poles from X° as well. The same lifted points are S-integral on this smaller affine curve: adjoining the values of f,g and then normalizing only uses monic integral equations after clearing a fixed set of denominators. Equivalently take the graph of (f,g), closed in X°×A², whose coordinate functions include the prescribed integral outputs. But an extra affine pole would remove at least a third geometric point and force finiteness by Siegel. So both factors are regular on X° after all.

On the resulting multiplication cover Euler's branch obstruction gives one simple zero divisor for the pulled-back repeat product. This forces one of the two regular factors to be a unit. Rational regular units of this nonsplit torus are constant: the two possible valuations at infinity are Galois conjugate, hence equal, and their sum as a principal divisor is zero. With product of size Θ(v²), a fixed nonzero factor forces the other to grow like v², which cannot fit in a square of side O(v).

This argument also applies when only the clock and factor outputs have been specified as rational coordinates of an algebraic relation: first take their algebraic image curve and normalize, avoiding the finitely many points where normalization is not an isomorphism. If the original construction omits U but still uses points of the fixed endpoint Pell clock, adjoin U by the finite fiber product and take a component occurring infinitely often. Likewise there are finitely many eligible offsets and phase menus, so on an infinite sequence one may keep the required noncentral repeat product fixed.

**Scope.** On any fixed positive nonsquare endpoint twist there is no fixed algebraic cover, or finite list of algebraic covers, producing a bounded-aperture 14-product singleton-endpoint bank at virtual cap 7708 for infinitely many integral parameters. This is an ineffectivity statement, not a bound for the last successful T. It leaves varying integer factorizations with no fixed algebraic relation, changing endpoint twists, and different phase banks open. It is not a Collatz descent claim.
