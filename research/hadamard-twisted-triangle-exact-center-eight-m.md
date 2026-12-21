# The twisted triangle center costs exactly 8m for dyadic m≥4

Take [Lagrange's twisted bank with unrestricted central squares](https://github.com/eliottcassidy2000/math/blob/7f31bc333257da3deb5fe9fe7d5f87f755cbc7c0/research/lagrange-twisted-triangle-non-elementary-center-linear-price.md): m=2^k triangles and a return that swaps two marks in the last triangle. The exact least center order is **8m for m≥4**. Together with the binary quotient of rank 2m this gives exact carrier order (8m)2^(2m). The existing cyclic construction attains it. For m=1,2 the elementary construction instead attains the orbital lower bound 4m.

Let w be the first triangle product, z the nonzero shared bit, and J the induced center automorphism. The return gives J^m w=w+z and J^(2m)w=w. The same holds after projection to the center's 2-part, so its automorphism group needs an element with 2-primary order at least 2m. The orbital lower bound is 4m; if the center has order less than 8m, its 2-part must have order exactly 4m, and the center cannot also have a nontrivial odd part.

## Finite abelian 2-groups cannot carry this orbit at order 4m

Write |C|=2^N, N=k+2≥4. It suffices to rule out an automorphism of order 2^(N−1): from an automorphism with that large a 2-part take its 2-primary power. Let e be the exponent index, so exponent(C)=2^e, and r the minimal generator count. On C/2C the order of a 2-element is at most 2^s with s=ceil(log₂ r), by the nilpotent Jordan bound. If a map is the identity modulo 2C, each squaring pushes its deviation one step deeper in the 2-filtration, by (1+T)^2=1+2T+T² and T(2^i C)⊂2^(i+1)C. Hence the original 2-element has order at most 2^(s+e−1). Since e+r−1≤N, this is already ≤2^(N−2) for r≥4 and whenever r=2 or 3 but the inequality is strict.

For r=1, an odd multiplier on Z/2^N has order at most 2^(N−2), by squaring to a unit congruent to 1 mod 8. What remains is C=Z/2^e × F₂^(r−1) with r=2 or 3. Write its 2-element in the form
     
    (a,v) ↦ (u a+2^(e−1) l(v), w(a mod 2)+D v).

Here u is odd and D is a 2-element on the lower F₂-space. Since N≥4, e≥2, so the top-right term does not affect the lower coordinate. If r=2 then D=1 and J² fixes the lower part and acts on the cyclic part by the multiplier u²+2^(e−1)l(w). Here e≥3. For e=3 this multiplier has order at most two (it is 1 mod 4), making J of order at most four. For e≥4 the multiplier is 1 mod 8, giving order at most 2^(e−2) for J. Both are below 2^(N−1).

If r=3, D²=1. After four iterations, the off-diagonal terms vanish because I+D+D²+D³=0. The extra top-left correction has parity l(I+D²)w=0 (the coefficients from the three possible intermediate lower steps are 3,2,1). Thus J⁴ acts by u⁴ on the cyclic part and fixes the lower space. For e=2,3,4 this is already the identity; for e≥5 it has order at most 2^(e−4) because u⁴≡1 mod 16. Again J cannot have order 2^(N−1)=2^(e+1).

Consequently no center of size 4m supports the required orbit once m≥4. The elementary exceptions and cyclic upper construction give the exact threshold. This is an orbit obstruction for ordinary finite abelian centers; it does not assert an automorphism-tower recurrence.
