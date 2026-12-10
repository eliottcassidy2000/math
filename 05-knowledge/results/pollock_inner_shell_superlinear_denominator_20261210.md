# The inner Pollock integral shell and a superlinear rational denominator bound

Euler found that a²+b²+c²=3m²+1, abc=m³ can have solutions at every completion but no integral solution. Building on the [large-prime local classification](pollock_inner_prime_local_sharp_threshold_20261210.md), the first integral shell has asymptotically sharp width 4m, and a marked quadratic obstruction forces superlinear rational denominators on primorial scales. No rational existence or rational Hasse-principle failure is asserted.

## The first integral shell

Use positive absolute values m+x,m+y,m+z, and let s=x+y+z, Q=x²+y²+z², D=a²+b²+c²−3m². Then s>0 for any nontrivial solution by AM–GM. The norm gives D=2ms+Q and the product gives m²s+m(s²−Q)/2+xyz=0, so
```
D=4ms+s²+2xyz/m.
```
For an integral nontrivial solution s≥1. If D≤4m then Q≤2m, so |xyz|≤(2m/3)^(3/2) and D≥4m+1−2(2/3)^(3/2)√m. The coefficient 4 is best possible: m=k(k+1) and legs k²,k(k+1),(k+1)² give D=4m+1.

Let W be the product of primes below 101 and take m=W^j. Every 0<D≤4m−2√m with D≡1 mod 8W is integrally forbidden but has real and integral p-adic solutions with distinct squares everywhere. At p|m set b=m and solve A²−(2m²+D)A+m⁴=0 at the unit root. It is a square for odd p by Hensel and is 1 mod 8 at 2, so take a²=A and c=m²/a; the three valuation levels differ. For p∤m use the large-prime classification. Over the reals the two positive roots straddle m², so b=m gives positive distinct legs. Thus there are Θ(m) such deficits on each scale.

## Rational denominators: the extra quadratic mark

Return to D=1. With a positive common denominator q, scale an alleged rational triple to integral legs with base M=qm. Its new norm deficit is q². The offsets x,y,z are integers with s=x+y+z>0. Write δ=q−4ms. The shell identity gives
```
Q=q(q−2ms),      q≥2ms,      δ=s²/q+2xyz/(q²m).
```
Uniformly for m≥100, |δ|<0.56s: first divide by q and use |xyz|≤(Q/3)^(3/2)≤q³/(3√3), obtaining |1−4ms/q|≤1/(4m²)+2/(3√3m). Thus t=q/(ms) lies between 3.98 and 4.016. Reinsert the exact Q to get |δ|/s ≤ 1/(2m)+(2t/(3√3))(1−2/t)^(3/2)<0.56.

At any odd prime ℓ|m the offsets have product 0, sum s, and squared sum q²≡δ² mod ℓ. Their monic root polynomial therefore reduces to
```
X [ X² − sX + (s²−δ²)/2 ] mod ℓ .
```
It splits only if 2δ²−s² is a square (possibly zero) mod ℓ. Over the integers this discriminant is strictly negative. Let Δ be its fundamental quadratic discriminant, with |Δ|≤4s². The quadratic character has value −1 at −1; choose the odd positive representative |Δ|−1 if |Δ| is even, or 2|Δ|−1 otherwise. It has a prime factor ℓ≤8s², necessarily odd, with character −1. The offset quadratic cannot split if this ℓ divides m.

Consequently if m is divisible by every odd prime through B, s>√(B/8) and every rational point has q>3.98m√(B/8). Take m=∏_(p≤B)p with B a large power of 2. Then log m≤2(log 2)B by dyadic sums of the central-binomial estimate (primes n<p≤2n divide binom(2n,n)). Thus q≫m√(log m) for this explicit family, if a rational point exists. For B≥101 the earlier local argument applies unchanged to D=1. The mark needed to see the obstruction is the negative discriminant of the residual quadratic *after* the putative global sum index is known; the primorial guarantees that a detecting prime is present.
