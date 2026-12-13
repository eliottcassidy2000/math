# Which anonymous four-point Paley marks restore every inner class?

Over F_q with q=p^r≡3 mod 4 and r>1, the [ordered four-point threshold](paley_field_marks_and_exact_class_fusion.md) and [Euler's unordered duad matching](https://github.com/eliottcassidy2000/translations/commit/8185fb556ce04088d3cd5ea6d13cb933b7f70535) kill the field part of the switching automorphism group. Even a plain unordered four-set can suffice, with no edges marked. The obstruction is exactly a three-cycle of the six cross-ratio descriptions. The count below is exact.

Normalize an ordering of the four points by PGL2 to infinity, zero, one, λ. Call λ generating if F_p(λ)=F_q. If 3 does not divide r, every generating λ works as a plain unordered set. If r=3^a u with 3 not dividing u, exactly 2B(p,r) generating λ fail, where
```
B(p,r) = Σ_(e|u) μ(u/e) [p^(3^(a−1)e) + 1 − ε_p],
ε_p = 1 if p=3, 2 if p≡1 mod 3, and 0 if p≡2 mod 3.
```
A nongenerating λ never works. In particular at q=27 there are 24 generating cross ratios, 6 bad and 18 good. The minimal size of a successful anonymous vertex set is four. The theorem concerns recovery of inner classes, not pointwise rigidity of the residual inner group.

## The exact obstruction

The six anharmonic maps (cross-ratio maps induced by reorderings of the four labels) form S3 and are defined over F_p. No nonidentity one fixes a generating λ in an odd extension r>1: their possible nontrivial fixed points satisfy polynomials of degree at most two. A field power σ can be realized by a semilinear automorphism preserving the unordered four-set only if σλ lies among the six descriptions. When σλ=hλ, the maps commute, and the order of σ equals the order of h because the respective actions are faithful on λ. Since r is odd, a nonidentity such field power has order three. Conversely its equation is sufficient: take h(x)=1/(1−x) or its inverse. These two maps permute infinity, zero and one and have determinant-one representatives; h inverse composed with σ preserves the four-set. Conjugating the normalized frame back through PGL2 preserves the square determinant condition, as in the ordered proof.

Therefore in the generating case the field ambiguity is either trivial or exactly the subgroup of order three, and for 3|r its two possible equations are
```
λ^(p^(r/3)) = h(λ) or h^(-1)(λ).
```
In the nongenerating case the automorphism of the field fixing F_p(λ) fixes all four points individually. Any surviving field component genuinely fuses split-torus classes by the ordered result. At most three points, even individually marked, can never suffice.

## Twisted-root count and exclusion of subfields

Set Q=p^(r/3). There are Q+1 solutions to x^Q=h(x) in F_(Q³), since x^Q(1−x)−1 is separable of degree Q+1 and none of its roots is 0,1 or infinity. Applying the equation three times shows every root belongs to F_(Q³). The same count holds for the inverse h, by swapping the field power with its inverse. The intersection of the two root sets consists of the ε_p fixed points of h, which are roots of x²−x+1 in the prime field (the extension degree is odd). No generating λ lies in that intersection.

For each subfield F_(p^d), d|r, the power x↦x^Q has either order one (d|r/3) or order three. In the first case the root count there is ε_p. In the other case it is p^(d/3)+1 by the same polynomial argument, also when the restricted power is the inverse field generator. Möbius inversion gives the generating count for one equation. In the divisor sum, the only nonzero terms pair d=3^a e with d=3^(a−1)e, yielding the stated formula. There is always at least one good generating value: for 3|r the total of all proper subfield sizes is at most Σ_(j≤r/3) p^j since r is odd, and at most 2(p^(r/3)+1) more values are excluded by the two equations. Their sum is strictly less than p^r for p≥3 and r≥3.

For q=27 the 18 good generating λ correspond to three PGL2 classes of unordered four-sets; the six bad generating λ form one class. This counts PGL2 shapes, not PSL2 switching orbits. It refines the duad matching proof by identifying exactly when the duad structure is needed. It remains a finite representation result, not a prime bound.
