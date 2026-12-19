# The sharp Chan–Pak collision error has exact exponent 1/20

For the synchronized sevenfold profile B(v)=22(v+1)+9g(v), put Q=d²/v for a collision B(v+d)=B(v) and Q*=81/124. For all sufficiently large such v,
```
Q−Q* ≫ v^(−1/20).
```
The [all-height-band witnesses](https://github.com/eliottcassidy2000/math/blob/c9fb47edaa301da19550379831d3b4bb6772b49a/research/chan-pak-sevenfold-collision-base-four-height-lock.md) attain this order, so the exponent is optimal. In fact the full-carry families describe **every** sequence with Q→Q*: eventually the carry parameters satisfy
```
J odd,   h+1=kJ,   k odd and divisible by 9,
u=2 or 4,  t odd.
```
Here h, s, J, u, t are as in the [four-suffix carry formula](https://github.com/eliottcassidy2000/math/blob/621d75ae9f8c1a93590b88bd5a66c63997fe444b/research/chan-pak-sevenfold-no-quarter-power-collisions.md); h is the adjacent-gap exponent, s the stripped width, and J the clean-reversal extension parameter. Apart from the two assignments of the gap bits, the old k=9 construction is the first admissible branch. This is a collision result for one special bank, not full Chan–Pak coverage.

## Four signed powers on a circle

By rigidity, along any sequence Q→Q*, the four-suffix formula applies and h,s,J tend to infinity. Use X=2^J, L=2^(h+1), r=2^s. A necessary congruence is
```
0 ≡ 62 Lr +62 r−9 L+K   (mod X+1),
K=9+6(c₀−η) ∈ {−21,−15,−9,−3,3,9}.
```
Put the four marked exponents on the circle of length J. Crossing the seam reverses the sign because 2^J=−1. Make the cut inside a largest gap, just before its next occupied point: after multiplication by a power of 2 (a unit), all representatives have exponents in [0,J−J/4]. For large J the signed sum is less than X+1 in magnitude, so it is exactly zero. Furthermore any gap of at least 8 between consecutive occupied integer exponents separates two independently zero sums: the sum below the gap has magnitude at most 154 times the largest lower power, less than the smallest upper power, which divides that lower sum. Iterating, each cluster obtained with gaps <8 must have sum zero. Every such cluster spans at most 21 exponents.

No singleton can cancel. If there are two clusters, each has two terms. The only two-term cancellation among the three nonconstant terms is that of the two coefficients of magnitude 62, since 62/9 is not a power of two. For those two terms to cancel requires h+1=kJ with k odd. The remaining two terms then force K=−9. That condition is equivalent to c₀−η=−3.

If there is one cluster, choose the constant term as origin, with signed seam crossings. Relative exponents a,b of L,r are integers of bounded magnitude; the exact lifted sum is
```
(1+λ)(62ρ−9) = −9−K,
λ=±2^a,   ρ=±2^b.
```
The right side belongs to {12,6,0,−6,−12,−18}. The only solution form is λ=−1, K=−9. To see this, for b≥0 the factor 62ρ−9 is odd and has magnitude ≥53. A negative a gives a noninteger except when 1+λ=0 (which already has a=0); otherwise the product is too large. For b=−1 the factor is 22 or −40. For a≥0 a nonzero product is too large. For a<0 the only integral product of magnitude at most 18 is ±11 with factor 22 and a=−1, which is not allowed. For b≤−2 the second factor has reduced denominator 2^(−b−1); a<0 only worsens it and a>0 gives an odd first factor. At a=0, λ=+1 can make the product integral only at b=−2, giving 13 or −49. This proves the asserted solution form. Again λ=−1 gives exact h+1=kJ with k odd, not merely a bounded offset.

## The cost of the marked integral lift

Now c₀−η=−3 selects u=2 or 4 and η=1. Set F=(X^k+1)/(X+1), an odd integer. In the exact collision equation the remaining prefix is
```
t = 31 r F /9 − (F+1)/2.
```
Hence 9 divides F. If J is even, X≡1 mod 3, so F is 1 mod 3. If J is odd, the standard elementary lifting-of-exponent rule for odd k gives ν₃(F)=ν₃(k) (or successively factor X^(3j)+1 by X^j+1; the cofactor at each factor of 3 has valuation 1). Thus J is odd and 9|k. Conversely for every such J≥3 and k, and r=2^s with s≥1, this t is positive and odd: its first term is even and F≡1 mod4. In the exact four-suffix formula either of the two middle assignments gives a collision. No sufficiency claim about near-sharpness at bounded s or J is needed.

## Convert the first bad bit to the rate

For near-sharp collisions the [three-term error budget](https://github.com/eliottcassidy2000/math/blob/8ba281872f3aeb0c92cddc6524b0ce1aa8ceda3b/research/euler-chan-pak-sharp-collision-unbalanced-cost.md) gives
```
Q−Q* ≫ 2^(−h) + 2^(−s) + 2^(−J) − O(m 2^(−m)),   m=h+s.
```
Indeed the first extra digit of the reversed comparison is at i=S−1=h+J+1 and the excess fraction E is at least 2^(−i). Its numerator charge nE is of order at least 2^(−J). The other two terms are the finite two-bit gap and the unavoidable 1 at place s of the larger address. Since h+1≥9J,
```
m+1≥9J+s≥10 min(J,s).
```
Thus at least one of the last two error costs is ≫2^(−m/10)≍v^(−1/20); the remainder is negligible. This argument applies to any putative violating sequence, since that sequence would be near-sharp. The all-band construction takes k=9 and s=J+O(1), attaining the order. The new obstruction is that 3-adic integrality of the *same carried prefix* forces a ninefold scale ratio; the real reversal error alone does not see it.
