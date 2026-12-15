# The tetrahedral Berggren cover at five has an explicit Kummer closure

The [four-port cross ratio](https://github.com/eliottcassidy2000/math/blob/f4ea8c70ff2e62d637aa3d130c6ef7267026e09e/research/berggren-cross-ratio-tetrahedral-specialization-at-five.md) has geometric Galois group A₄ in characteristic five and arithmetic group S₄ over F₅. We can make its tetrahedral and orientation registers explicit: the actual Galois closure over K=F₂₅ is
```
λ=u³,
K(u)( sqrt((u−1)(u−ω)), sqrt((u−1)(u−ω²)) ),
```
with ω a primitive cube root. These are the two independent binary sign registers; their product gives the third. The three branch sites u=1,ω,ω² are permuted by the quotient of order three. Arithmetic Frobenius exchanges ω and ω², so it interchanges the corresponding two marked quadratic subfields. This is the tetrahedron's orientation lift in the actual cross-ratio cover, not simply a labeling of a four-point stencil.

## Why the constants really disappear

The discriminant calculation gives the constant field F₂₅, since the arithmetic S₄ group over F₅ has geometric A₄ of index two. Over K quotient the closure by its normal Klein group V₄. The resulting cyclic cubic cover of the λ line branches only at 0 and infinity, where the original inertia has order three. K contains ω, so Kummer theory and the divisor of a rational function give a coordinate u with λ=c u³ for some c∈K×. Indeed the Kummer generator can be adjusted by a rational cube to leave only one factor of λ (invert or square the generator to choose exponent one).

At λ=1 the four-sheet polynomial is (t²+4t+2)² mod 5; its two distinct roots are K-rational. In the A₄ closure the inertia is a double transposition with those two orbits. The decomposition group must preserve the two orbits **individually**, because their t-values are rational. The subgroup of A₄ preserving each pair individually is the inertia itself. The residue field at these places in the Galois closure is consequently K. In particular the three u-points over λ=1 are K-rational, so c is a cube and we may rescale u to arrange λ=u³.

The V₄ extension over K(u) branches just at 1,ω,ω², each with a different order-two inertia. Its three quadratic subfields are therefore the square roots of the products of two branch factors, up to constants. For the subfield ramified at 1,ω, evaluate the radicand at u=ω². Its residue must be a square because the full decomposition group at that point is inertia. The product (ω²−1)(ω²−ω) is the derivative 3ω of u³−1 there, a square in K (3 is already in F₅ and ω has odd order). Thus its constant is a square. At u=ω the same argument applies to the other radicand. This proves the displayed model over K, not merely over its algebraic closure. Frobenius over F₅ exchanges the two ramification labels over λ=1 not fixed by it and exchanges these subfields; equivalently, use the normalization of u with the fixed u=1 branch so that it acts on ω by inversion.

## Explicit genus-zero chart and the four-sheet quotient

Dividing the two square roots by u−1 gives s,t with
```
s²=(u−ω)/(u−1),    t²=(u−ω²)/(u−1),
u=(s²−ω)/(s²−1),   t²+ω²s²+ω=0.
```
Thus the closure is a literal conic. It has a K-point at s=0 since −ω is a square in K, so projection from that point gives a rational parametrization. The deck group is (V₄⋊C₃=A₄); quotient by a point stabilizer of order three recovers the original four-sheet field. The sign comparison is combinatorial: this is a three-cycle acting on the three *named nonzero* signs, the same combinatorial action as on perfect matchings of the marked tetrahedron. This does not attach a consequence to further Fermat primes.

Archive parallels: [the three tetrahedral pairings](https://github.com/eliottcassidy2000/math/blob/1001c3d6f77c64816a884bbebad3911fb0b13290/research/moore-platonic-3-to-5-and-marked-pythagorean-ports.md) preserve their names under the cyclic action; [the side-three unit check](https://github.com/eliottcassidy2000/math/blob/f7665fbd514d250b87c7f5c38691ae2b52fe50b4/research/rule90-mixed-center-ternary-unit-sign-restores-smith.md) keeps a sign after matching valuations; [the exact binary transition rank](https://github.com/eliottcassidy2000/math/blob/4da992b5686131aa4a1d7244b0f06dda2679c167/research/rule90-mixed-center-binary-one-transition-rank.md) keeps the same coordinate across a gluing. Here the Kummer constants are fixed by a literal residue split, not set to one by an unmarked normalization.
