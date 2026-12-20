# Greedy CRT optimizer tails lie in a thin strip near the one-slot line

Write R=T2/T1 and H=T4/T1 for the normalized products of a tail beyond the explicit separation cutoff Q. For an **optimizing** tail, the universal line and cubic bounds can be sharpened to
```text
3R−2 <= H <= 3R−2 + 2^19 Q^(−7/3).
```
After keeping the first selected weight a explicitly, the corresponding strip around the resulting affine line has width O(a^(28/9)). In conjunction with the [bounded-tail dominance test](https://github.com/eliottcassidy2000/abstract-structures/blob/679255fc60299f59fa94653f0672be1ba7f5344d/abstract-concepts/gilbreath-crt-two-knot-bounded-tail-dominance.md), this gives a two-endpoint pruning test even for a negative coefficient of H: test against the affine upper edge of the strip. Comparing against the cubic as well can only improve the test. It need not resolve all ties.

## Pair-mass identity

Set u_i=x_i/(1−x_i) and F(s)=product_i(1−s u_i). Then R=F(1), H=F(3), and
```text
H−3R+2 = integral_0^1 2s F''(s) ds + integral_1^3 (3−s) F''(s) ds.
```
This follows by Taylor expansion with integral remainder at 0; constants and first derivatives cancel. For x_i<=1/64 all factors are positive throughout [0,3]. Differentiate the finite products, then pass to the limit (the series of second-derivative terms is absolutely and uniformly bounded by 2 sum_(i<j) u_i u_j). Thus
```text
6 H sum_(i<j) u_i u_j <= H−3R+2 <= 6 sum_(i<j) u_i u_j.
```
The lower derivative bound uses that every partial product with two factors omitted is at least H, for every s in the integration range. This also shows the strip gap is asymptotic to the named pair mass as tail mass tends to zero, not to the square of total tail mass.

## Use separated scales rather than a uniform cap alone

Let a be the largest weight and let r be the sum of all other weights. With u_i<=2x_i, the upper bound is at most 24(ar+r²/2)<=28ar when r<=a/3. That last inequality follows from the established factor-four separation above Q. [The cube-scale sharpening](https://github.com/eliottcassidy2000/math/blob/3cbceb9af7289b5b5e926522932ab15f25aa194f/research/shannon-gilbreath-crt-cube-scale-effective-roster.md) bounds the second weight by 8192 a^(4/3); hence r< (4/3)8192 a^(4/3). This proves the displayed strip using a<1/Q. After recording a, write R=r_a R' and H=h_a H', where r_a=(1−2a)/(1−a) and h_a=(1−4a)/(1−a). Apply the same estimate to the remaining tail, of first weight b<=8192 a^(4/3). Its upper line is H'<=3R'−2+2^19 b^(7/3), which yields the exponent 28/9 after multiplying by h_a<=1. A dyadic rational upper bound on Q^(−7/3) can be used instead of a real power in the test.

This is intentionally not an envelope for arbitrary admissible tails. For a dominance comparison of equal-mass prefixes, only the potentially optimal weaker branch's tail needs to be tested: if the stronger prefix has a strictly larger score with that same tail, its transplanted profile has positive advantage at the purported maximum mass. All primes beyond the common cutoff remain available, so a sufficiently small fresh weight would then beat the maximum. The argument is for the fixed-carrier CRT comparison, not consecutive primes.
