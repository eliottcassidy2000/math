# Directional square-scale Mondrian gaps and complete minimum Pell orbits

This extends the [sharp absolute gap 768](https://github.com/eliottcassidy2000/math/blob/3b78489f082d9285ee3c6c3faf4eb0f52d64a096/research/mondrian-square-axis-scales-sharp-768-pell-gap.md) and separates the two directions. On the same 24-tile pattern, with square scales a=x²,b=y², the minimum **wider-than-tall** gap is **3192 = 24·133**, attained at x=7008,y=10955. The minimum **taller-than-wide** remains 768 = 24·32. Each directional minimizing level has exactly two Pell orbits, and every positive solution at either level is strict and coprime. Unlike the ordinary Bézout sign reflection, the two signs do not share a minimum absolute gap.

Put D=672x²−275y². The positive integers 1 through 133 pass the following quadratic-residue filters:
- After 512: 5,13,20,21,29,37,45,52,53,61,69,77,80,84,85,93,101,109,112,116,117,125,128,133.
- Then 27: 13,37,52,61,69,85,109,112,117,133.
- Then 25: 13,37,52,112,117,133.
- Then 49: 13,52,117,133.
- Then 11: only 133.

At D=133 the width bank deletes nothing: no reduced forbidden stretch m/n has a positive 672m−275n dividing 133. At D=−32 the earlier theorem verifies the only raw collision is not square-scaled.

## Complete orbit reduction

Let E=202119548401+470172621√184800; its norm is 1. Write z=√672 x+√275 y, with z>0. Its conjugate is D/z. Multiplication by E maps integer root coordinates bijectively by the unimodular map in the first note. By a unique integral power of E, place z in the half-open interval [√(|D|/E),√(|D|E)). Then
    x=(z+D/z)/(2√672),   y=(z−D/z)/(2√275).
For D=133 this gives 0<x<145000, while for D=−32 it gives |x|<70000 and y>0 (use E<405·10^9). Check squares at just these bounded x. The reduced seeds are (7008,±10955) and (±87,136), respectively. Both seeds in each pair do lie inside the half-open interval, as can be checked by bounding the larger conjugate sum and using z·|D/z|=|D|. They give distinct orbits by uniqueness of reduction. All four are coprime, and the recurrence preserves it. Both positive fundamental seeds attain the least-area member on their sign because the search rules out smaller positive x and the reduction map grows x after leaving this band.

The underlying proof moves match the published [prime-marked sign frontier](https://github.com/eliottcassidy2000/math/blob/e0fe994c2e682cd78c92c685772e372d12e44323/research/mondrian-prime-family-exact-nonminimum-gap-window.md) (signs need not have equal budgets), [Collatz Pell square receipts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/collatz-square-join-pell-mod19-three-realized-cells.md) (promote an exact hit to an orbit), and the [three-strip merger exclusion](https://github.com/eliottcassidy2000/math/blob/a9ba8957ee08017ea4ec5b79aad9880b48dec6c1/research/collatz-petersen-third-strip-exclusion-through-32.md) (finite arithmetic exclusions certify a global obstruction only after the reduction bound). The square-scaled budget frontier [can change winner infinitely often](https://github.com/eliottcassidy2000/math/blob/21af361a2b462ff09090597a3bc905c6d9cc89ca/research/heraclitus_mondrian_square_axis_infinite_minimum_gap_interruptions.md); the statement here fixes the two minimal directional gaps, not their budget-optimality.

```python
from math import isqrt, gcd
ds=set(range(1,134))
for m in (512,27,25,49,11):
    s={x*x % m for x in range(m)}
    r={(672*x-275*y)%m for x in s for y in s}
    ds={d for d in ds if d%m in r}
assert ds=={133}
def roots(d,xs):
    out=[]
    for x in xs:
        q,r=divmod(672*x*x-d,275)
        if q>0 and not r and isqrt(q)**2==q:
            out.append((x,isqrt(q)))
    return out
assert roots(133,range(1,145000))==[(7008,10955)]
assert roots(-32,range(-69999,70000))==[(-87,136),(87,136)]
assert gcd(7008,10955)==gcd(87,136)==1
from fractions import Fraction
w=[768,1280,14080,1408,12672,1584,11088,1848,7700,1540,5775,1925,
   4200,1575,1920,6720,1680,3465,2688,1792,2240,5040,5376,8960]
def determinant(r):return 672*r.numerator-275*r.denominator
assert not any(d>0 and 133%d==0 for d in
    [determinant(Fraction(4435200,a*b)) for i,a in enumerate(w) for b in w[i:]])
```
