# Ternary endpoint decoding at every persistent chart depth

The [mod-three suffix decoder](https://github.com/eliottcassidy2000/math/blob/7a8a3fe5cb1bb5cafe0fd953b102f06ed6bad5ec/research/collatz-bounded-gap-ternary-endpoint-isometry.md) lifts to a self-similar hierarchy. Fix h≥1 and keep table label M=4x+s divisible by 3^h along a segment of odd-to-odd hops. Put q=3^(h−1). The allowed halving depths are exactly the odd multiples of q (as congruence conditions on the labels). Of these, choose any known alphabet with at most one representative per class modulo 6q. For r marked hops, the endpoint modulo 3^(h+r) recovers the full depth suffix. Two words whose common suffix has length t<r have terminal difference with valuation exactly h+t, irrespective of their admissible starts. The raw single endpoint modulus is sharp whenever the alphabet has at least two letters.

## One digit per hop

Write M=3^h Z. The scaled label transport is
```
Z' = (3Z + s(2^a+1)/3^h)/2^a.
```
Since 2^q≡−1 mod 3^h and v₃(2^q+1)=h, the mod-3 value of (2^a+1)/3^h for a=q·u with odd u is K u mod 3, where K=(2^q+1)/3^h is a unit. Indeed the expansion of (−1+3^h K)^u gives −1+u·3^h K modulo 3^(h+1). The denominator 2^a≡−1 mod 3, so Z'≡−s K u mod 3. Thus the three classes u=1,3,5 mod 6 write distinct trits. Read the last trit, identify a, and invert the affine hop, spending one ternary digit. A differing last digit means a valuation-h difference in M. Each subsequently shared hop multiplies the difference by 3/2^a and raises that valuation by one.

All finite marked words occur on both rails: append a terminal odd bit to enforce each specified valuation, prescribe M≡0 mod 3^h independently, and take infinitely many positive solutions by CRT. All images for a fixed word form exactly one residue class modulo 3^(h+r) once small-height constraints are ignored. Indeed increasing the original seed by 2^A·3^h, where A is the sum of the r depths, increments the terminal height by 3^(h+r). The union therefore has exactly |A_alphabet|^r distinct endpoint classes modulo the read modulus.

## Why high chart depth and high suffix precision are different

A fixed mod-3^h chart mark says the next depth is an odd multiple of 3^(h−1). It does not retain the choice among its three lifted classes. Those choices become the base-three suffix digits under the translation above. Conversely, higher suffix precision cannot make an unrestricted alphabet with two representatives of the same class immediately decodable: both produce the same first new trit, and a more precise read then needs extra marks or compatibility conditions. The isometry is an exact restricted-alphabet statement, not a proof that a fixed Collatz orbit eventually stays in such an alphabet.

This complements the [ordered 5 versus 3^h return tariff](https://github.com/eliottcassidy2000/math/blob/928f8d7ec224d524c0608b125c0854fefc574fb6/research/collatz-five-twentyseven-seam-even-run-surcharge.md): the mixed-modulus cost records the depth classes mod four, while this endpoint read records their quotient by q mod three.
