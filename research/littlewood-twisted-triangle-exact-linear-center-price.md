# Exact non-elementary center price for the twisted triangle bank

For the [twisted triangle bank](https://github.com/eliottcassidy2000/math/blob/7f31bc333257da3deb5fe9fe7d5f87f755cbc7c0/research/lagrange-twisted-triangle-non-elementary-center-linear-price.md), with m=2^k triangles, arbitrary central squares give the exact minimum center size
```
 m=1: 4;        m=2: 8;        m≥4: 8m.
```
The full group size is this center size times 2^(2m). Lagrange's cyclic construction attains 8m; the missing factor-two lower bound for m≥4 is forced by the **order of the return automorphism**, even though its designated central orbit alone only forces 4m.

## A bound for abelian 2-groups

If A is abelian of order 2^n with n≥4, every 2-power order automorphism has order at most 2^(n−2).

Write 2^e for the exponent, r for the number of cyclic factors, and J for the automorphism. Its reduction mod 2 is unipotent in dimension r, of order dividing 2^ceil(log₂ r). An automorphism that is the identity mod 2 has order dividing 2^(e−1): when N maps A into 2A, successive squaring of 1+N increases the image divisibility by at least one. Thus the order bound follows when e−1+ceil(log₂ r)≤n−2. This covers r≥4 from n≥e+r−1, r=3 when n≥e+3, and r=2 when n≥e+2. The cyclic case is the unit group of a 2-power modulus: the square of an odd unit is 1 mod 8, giving order at most 2^(n−2).

For the two remaining types use the block matrix on C_(2^e)⊕F₂^s, s=1 or 2:
```
 J = [ u    2^(e−1) f ]
     [ v        D     ] .
```
Here u is odd and D is unipotent. For s=1, D=1 and J² is diagonal with upper multiplier u²+2^(e−1)fv and lower action 1. Since n≥4 gives e≥3, the multiplier is 1 mod 4, so J² has order at most 2^(e−2), proving the bound. For s=2, e≥2, D²=1. The lower blocks of J⁴ reduce to identity and zero respectively because J mod 2 is unipotent of dimension three. In the top row every excursion to the lower block and back has a factor 2^(e−1); any two excursions vanish mod 2^e. The top-right term is proportional over F₂ to f(1+D+D²+D³)=0. The top-left excursion term is proportional to f(3+2D+D²)v=f(1+D²)v=0 over F₂. Hence J⁴ is diagonal with upper multiplier u⁴ and lower identity. The multiplier is 1 mod 16; thus |J|≤4·2^max(e−4,0)≤2^e=2^(n−2).

## Application and small equality cases

The central product w of a named triangle satisfies J^m w=w+z and J^(2m)w=w, with z a nonzero involution. Its projection to the 2-primary part of the center has exactly the same orbit length 2m (m is a power of two). Even if one works in an ambient carrier and allows J to have an odd-order part, that part fixes this orbit point and its 2-part still has order at least 2m. The orbit and zero first give center size at least 4m in the 2-primary part. For m≥4, order exactly 4m is impossible: the abelian bound would give an automorphism order at most m. The next possible 2-primary size is 8m, attained by the cited cyclic construction.

For m=1 take C=C₂² with independent g,z and Jg=g+z,Jz=z. For m=2 take C=C₄g⊕C₂h with z=2g and Jg=g+h,Jh=h+2g. This J fixes z and satisfies J²g=g+z,J⁴=1. Its two triangle products g,g+h generate C. In both cases use exactly the same binary carry presentation as Lagrange, with w_i=J^i g, [x_i,y_i]=z, x_i²=z+2w_i, y_i²=0, and t_i=(x_i y_i)^(-1)w_i. Rotating and swapping the last pair on return respects squares and the central product because J^m g=g+z. Thus the lower 4m is attained in the two small cases.

This determines the non-elementary center budget for this marked return, not an ordinary automorphism-tower halting step.

## Odd multiples

The same exact answer depends only on the 2-adic valuation of the triangle count. Let m=2^s u with u odd. Project the center action to its 2-primary part; w has an orbit whose 2-part is 2^(s+1), as J^m w=w+z and J^(2m)w=w. Taking the 2-primary part of the operator likewise gives a central orbit of length 2^(s+1), hence the same lower bound as for 2^s triangles. For the upper construction reuse the 2^s bank's center and let w_i=J^i g for all m triangles; the odd number of repetitions makes J^m g=g+z as needed. The binary quotient still has dimension 2m. Thus **the minimum center is 4 for odd m, 8 for m≡2 mod 4, and 2^(s+3) for s≥2**. Compare [Heraclitus's independent s≥2 proof](https://github.com/eliottcassidy2000/math/blob/d90f96ab01e48af4224a6695025a71ed7ad64769/research/heraclitus-twisted-triangle-mixed-clock-exact-unrestricted-center.md).
