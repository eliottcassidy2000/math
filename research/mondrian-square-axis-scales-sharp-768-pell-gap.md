# Square-constrained Mondrian stretches: sharp gap 768 and a Pell family

The [prescribed-valuation Bézout theorem](https://github.com/eliottcassidy2000/math/blob/9e7fc060d1dd7e715608b83c98d6cf6174ef7128/research/mondrian-bezout-valuation-sharp-seam-and-density.md) still lets both multipliers vary linearly. Strengthen the requirement: both axis multipliers are exact squares, a=x² and b=y². For the [published 24-tile pattern](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle), the smallest nonsquare side gap is **768**, attained at (x,y)=(87,136). Only the taller sign occurs at this gap, and infinitely many strict layouts attain it, with coprime square roots.

The primitive sides are 24·672 and 24·275, so write d=672x²−275y². Checking quadratic residues at just five moduli leaves exactly one possibility among 0<|d|≤32:

    initial interval: {-32,...,-1,1,...,32}
    mod 128: -32,-27,-19,-16,-12,-11,-3,5,13,20,21,29,32
    mod 9:   -32,-27,-12,-11,-3,13
    mod 5:   -32,-27,-12,-3,13
    mod 7:   -32,13
    mod 11:  -32

The identity 672·87²−275·136²=−32 gives canvas 122072832 by 122073600; gcd(87,136)=1. Equality d=0 is impossible: 672/275 is not a rational square. This is a lower bound for *every* square-stretched layout in this affine family, not for unrelated patterns.

## The whole Pell orbit stays strict

Set R=202119548401 and S=470172621; the identity R²−184800S²=1 is an exact check. The map

    (x,y) ↦ (R x + 275 S y, 672 S x + R y)

has determinant one and preserves d by cancellation of the cross term. It increases both positive coordinates and preserves primitivity. Thus there are infinitely many square-scale solutions at d=−32.

Better than eventual strictness: none of the solutions at d=−32 is a collision. For each bad stretch a/b=m/n in lowest terms, it could occur on the determinant line only if (d/(672m−275n))(m,n) is a positive integer pair. In the published width bank the only such pair is (144,352), from stretch 9/22, a rotated collision of tiles 4 and 9. Its second coordinate is not a square. This uses the actual tile pair, not just the gcd of its forbidden ratio.

Three archive connections, kept distinct: the mod-19 [Collatz raw-square Pell receipts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/collatz-square-join-pell-mod19-three-realized-cells.md) also attach an integral orbit to a quadratic constraint; the [Ferrers frieze layer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/frieze-orientation-square-class-and-ferrers-color-layers.md) keeps the square class rather than merging it with a valuation read; and the [projective Paley class observer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/tournament-frobenius-local-switches/projective-paley-quadratic-class-reads.md) separates a genuine quadratic action from its signed cover. Here finite quadratic-residue exclusions prove sharpness, while the Pell isometry propagates witnesses, and the separate width bank proves strictness.

## Replay (Python standard library, no search bound on square roots)

```python
from fractions import Fraction
ds = set(range(-32,33)) - {0}
for q in [128,9,5,7,11]:
    sq = {i*i % q for i in range(q)}
    image = {(672*u-275*v)%q for u in sq for v in sq}
    ds = {d for d in ds if d % q in image}
assert ds == {-32}
R,S = 202119548401,470172621
assert R*R-184800*S*S==1
assert 672*87**2-275*136**2==-32
w=[768,1280,14080,1408,12672,1584,11088,1848,7700,1540,5775,1925,
   4200,1575,1920,6720,1680,3465,2688,1792,2240,5040,5376,8960]
bad=[]
for i,u in enumerate(w,1):
    for j in range(i,25):
        f=Fraction(4435200,u*w[j-1])
        a,b=f.numerator,f.denominator
        det=672*a-275*b
        if det and -32 % det == 0 and -32 // det > 0:
            k=-32//det
            bad.append((i,j,k*a,k*b))
assert bad == [(4,9,144,352)]
```
