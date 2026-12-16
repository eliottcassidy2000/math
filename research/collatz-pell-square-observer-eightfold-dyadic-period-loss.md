# Actual square values can hide an eightfold Pell period

The [linear one-coordinate observer](https://github.com/eliottcassidy2000/math/blob/0a009edbc4551490c909273afb5fb9a2bd709694/research/collatz-pell-dyadic-one-coordinate-observer-periods.md) reads x_j or y_j. A square-marked table can instead read only x_j² or y_j². Even keeping the entire infinite stream of these **values** can lose another phase bit. This is distinct from the still coarser question whether an unknown value is a square.

Let (x_j,y_j) be the orbit of the positive integer unit matrix M=((u,Dv),(v,u)) with norm N=x²−Dy² fixed. Write A=u²+Dv². Both square streams satisfy exact inhomogeneous recurrences:
```
x_(j+2)² = 2A x_(j+1)² − x_j² +(1−A)N,
y_(j+2)² = 2A y_(j+1)² − y_j² +2v²N.
```
For example expand (x+y√D) ε^j and its conjugate; the square of the first coordinate is a sum of the two exponential modes ε^(±2j) plus N/2. The second-coordinate formula follows by the identity x_j²−Dy_j²=N, which yields (A−1)/D=2v². Equality of the first two square readings between a vector and its time shift is therefore sufficient and necessary for equality of all readings. This remains valid modulo powers of two because the recurrences are integral.

## Exact high-precision dyadic losses

For sectors (D,u,v)=(2,3,2) and (6,5,2), take a primitive vector, and precision 2^a with a≥8. Each entry c in the following table means the period is exactly 2^(a−c):
```
primitive initial vector     full pair   x²-stream   y²-stream
x odd, y odd                     1           3           2
x odd, y even                    1           4           3
x = 2 mod 4, y odd               2           4           3
x = 0 mod 4, y odd               2           5           4
```
So the squared x-stream can lose a factor eight and the squared y-stream a factor four. For instance (1,0) at precision 256 has full period 128, x²-stream period 16, and y²-stream period 32. Reading more of the same square cannot recover the missing phase.

For a proof use the exact [dyadic matrix valuation](https://github.com/eliottcassidy2000/math/blob/0a009edbc4551490c909273afb5fb9a2bd709694/research/collatz-pell-dyadic-one-coordinate-observer-periods.md): at t=2^j, j≥2, the diagonal increment has valuation 2j+2, the lower off-diagonal j+1, and the upper off-diagonal j+2. If y is odd, Δx has valuation j+2 at both observations; if x is odd, Δy has valuation j+1 at both. To square a difference multiply by 2x+Δx, or 2y+Δy.

If x is odd its sum factor has valuation 1 at both times, so the linear x-stream valuation from the cited table simply increases by one. If x≡2 mod4, this congruence persists at the next time and each sum factor has valuation 2. If x≡0 mod4 and y odd, at least one of x and x_1 has valuation exactly two, as Dv has valuation two and u is odd. The minimum sum-factor valuation across the two observations is consequently 3. This proves the x² column as invisibility thresholds j+c. The y² column follows the same way: if y odd the linear threshold increases by one; if y even and x odd at least one of y and y_1 has valuation exactly one, so the minimum sum factor has valuation two. Since every stream period divides the full dyadic period, it is a power of two. For a≥8 even 2² is never invisible (maximum threshold is 7), so no small power omitted in the calculation can intervene.

## The odd-prime comparison

At an odd unramified p let r be the unit order mod p and assume r∉{1,2,4}; this holds at 11,19,41,641 for all three sectors 2,3,6 of the [marked Pell clock](https://github.com/eliottcassidy2000/math/blob/ad13cf5d9c7285d510aae229345908afa6b34e66/research/collatz-square-spill-pell-receipt-and-four-exact-clock-orders.md). The two exponential modes of the squared stream are independent already from two observations: their determinant is ε^(−2)−ε², a unit. For a primitive vector at least one conjugate component is a unit. A return of either squared stream forces ε^(2t)=1 on its component and hence, by norm one, on the entire ring. Conversely this equality obviously returns the squared stream. Thus the exact period at precision p^a is r·p^(a−1)/gcd(r,2) at those clocks; in particular the halves at 641 are 160,321,321 in sectors 2,3,6. The dyadic factor-eight loss is not a generic feature of reading square values at odd precision.

The comparison does not change Collatz path legality or prove a square-preserving rival for any new word. It specifies what a combined terminal unit / root phase guard must retain: one stream of squared coordinates can provably alias the true marked root cycle.
