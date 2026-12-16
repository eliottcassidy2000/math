# The 7–21–63 ladder: binary clock, tournament birth, and square-sum edges

Let a_k=(7·3^k−1)/2 and b_k=(7·3^k+1)/2, k≥0. The first three rungs are (3,4), (10,11), (31,32), with sums 7,21,63. Compare the [Collatz reciprocity ray](https://github.com/eliottcassidy2000/math/commit/cc2c7cf6feffdaf1fc58e78018ab6b5cc16c179c), the [7/21/63 Hamilton-count birth problem](https://github.com/eliottcassidy2000/math/commit/ddf35d7bcd80655d3f4bf6109568b258beeb761b), the [square-sum ladder archive](https://github.com/eliottcassidy2000/math/commit/43000352e6f5e0a52d65c74f97e7e4274deb3850) (which explicitly warns against importing unverified claims), and the [separate 21/63/147 divisor atlas](https://github.com/eliottcassidy2000/math/commit/d3a94b8e289856e3db9ea5960defaa88edbb8c44).

The signed affine equalities are a_(k+1)=3a_k+1 and b_(k+1)=3b_k−1. They do not run two actual shortcut orbits in step: a_k is odd exactly at even k, while b_k is odd exactly at odd k. The sum remembers ×3, not which signed branch is geometrically marked.

## Zsigmondy: first term versus first divisor

The order of 2 modulo 7 is three. For j≥1, 7·3^j divides 2^n−1 iff n is divisible by 2·3^max(1,j−1). Indeed n must be even for 3 to divide and a multiple of three for 7; binomial lifting gives v₃(2^n−1)=1+v₃(n/2) for even n. Thus 7 first divides at n=3, and **both 21 and 63 first divide at n=6**. But 21 is not a Mersenne term. The 63 term is the [Bang–Zsigmondy exception](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/00CB15A420148CB9BE84C79DA82DEB03/S0308210520000062a.pdf/bounding-the-maximal-size-of-independent-generating-sets-of-finite-groups.pdf#page=4): all its prime factors were already born (3 at exponent 2, 7 at exponent 3). The only positive Mersenne terms supported on {3,7} are 1,3,7,63, since every other exponent would require a primitive prime with multiplicative order other than 2 or 3. Therefore the full rung-sum ray meets the Mersenne values in exactly {7,63}. Starting with j=3, first divisibility occurs at exponent ≥18 and the Mersenne term then brings in a prime off the ray.

## Square-sum graph: no square edge touches the lower rail

For k<l put C=7·3^k(1+3^(l−k))/2. The four sums have values C−1,C,C,C+1.
- C−1 is −1 mod 7 and is never a square.
- C can be a square only if k is even, since v₃(C)=k. After removing that power of 3, the unit factor 7(1+3^(l−k))/2 is 2 or 3 mod 4, so it is never a square either.
- If l−k is odd, C+1 is 3 mod 4. If l−k is even and k is odd it is 2 mod 4. Thus only two **even-index upper rungs** can be adjacent.
- Inside a rung the sum is 7·3^k, not a square. There is also an exact norm distinction: a_k²+b_k²=(49·9^k+1)/2 is a square for k=0 (the 3–4–5 triangle), but for k≥1 it is 2 mod 3.

The three displayed rungs have precisely one square-sum edge: 4+32=36. No consecutive rungs anywhere have an edge. The finite replay below found no other edge through rung 512. This is not a claim of uniqueness on the infinite ray.

## A quadratic gap between possible large connected rungs

If even 4≤k<l are connected by an edge, then
```
l ≥ (2 log 3 / log 28) k² − 2k  = 0.6593906738… k² − 2k.
```
Write A=3^k, and z²=1+(7/2)(A+3^l). Mod A, z²=1, so z=jA+ε, ε∈{1,−1}. If l<2k, evenness gives l≤2k−2 and z< A−1 for k≥4, contradicting that congruence. For l≥2k put t=l/2−k. Expanding the square gives
```
(2j²−7·3^(2t)) A = 7−4εj.
```
The left factor is a nonzero integer by parity. Since z<2 A·3^t, we have j≤2·3^t and hence A≤7+8·3^t. For A≥81 this is impossible when t≤k−2, so l≥4k−2.

Now take m=floor(l/(2k))+1≥2. The preliminary gap ensures l≥(m+1)k (at l=4k−2 use m=2; at l≥4k use floor(l/(2k))≥2). The binomial polynomial
```
P_m(A) = Σ_(h=0)^m binomial(1/2,h) (7A/2)^h
```
squares to 1+7A/2 modulo A^(m+1) in Z₃. Thus z≡±P_m(A) mod A^(m+1). The multiplier D=2^(3m−1) clears every denominator: for h≥1 the coefficients have absolute value C_(h−1)7^h /2^(3h−1), with C_i the ordinary Catalan numbers. If c_m is the absolute leading coefficient, c_m≥49/32 for m≥2 and every earlier coefficient has absolute value ≤(8/7)c_m (the only initial drop is from h=1 to 2). It follows that
```
(1−8/[7(A−1)])c_m A^m ≤ |P_m(A)| ≤ (1+8/[7(A−1)])c_m A^m.
```
Evenness of l gives z<2·3^(l/2)≤(2/3)A^m. In particular D(z±P_m(A)) is nonzero, while either expression has absolute value at most 2D c_m A^m ≤ 28^m A^m. One of them is divisible by A^(m+1); hence 28^m≥A. Substituting m≤l/(2k)+1 proves the bound. The mechanism is a square-root forward/reverse receipt: a long forced ternary congruence, plus a real upper bound on the same marked integer, not an isolated local square test.

## Tournament comparison, with an independent 63 witness

In the archive’s [Hamilton-path spectrum](https://github.com/eliottcassidy2000/math/blob/main/06-writeups/research-document-for-mathematicians.md), 7 and 21 are excluded, but 63 occurs even in a strong tournament. For an explicit replay, label vertices 0–7 and let the out-neighbor bitmasks be
```
[12,125,136,128,237,205,13,67].
```
The graph is strongly connected and the standard subset/end-vertex path recursion gives 63. Ordinally adjoining the directed triangle multiplies the Hamilton-path count by three, so the unrestricted spectrum contains all later rungs. This does not say the enlarged tournament remains strong, or produce 7 or 21 by dividing. The [Chan–Pak endpoint atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/e83dc8c982e13bbfc35fa85bf0b774c9739ae00f) is the analogous warning on the tournament side: a scalar count forgets which start/end witnesses actually glue. On the square-sum ladder the scalar multiplication is equally insufficient, and any later edge has to cross a quadratic rung gap.

```python
from math import isqrt
d=[7*3**k for k in range(513)]
assert [(k,l) for k in range(0,513,2) for l in range(k+2,513,2)
        if (s:=(d[k]+d[l])//2+1)==isqrt(s)**2]==[(0,2)]
R=[12,125,136,128,237,205,13,67]
from functools import lru_cache
@lru_cache(None)
def paths(left,v):
    if not left:return 1
    return sum(paths(left^(1<<w),w) for w in range(8) if left & R[v] & (1<<w))
assert sum(paths(255^(1<<j),j) for j in range(8))==63
for i in range(8):
    reached=1<<i
    for _ in range(8):
        for j in range(8):
            if reached>>j&1:reached |= R[j]
    assert reached==255
```

This is an exclusion within one induced square-sum graph and a comparison of three clocks, not a proof of unrestricted Collatz, strong tournament coverage, or square-sum Hamiltonicity.
