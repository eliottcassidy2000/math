# The integral signed-square order: idempotents need 2, exchange needs 3

The [signed 2–3 sunrise square](hadamard_sunrise_marked_isogenies_signed_two_three_square_20261212.md) yields A²=−2, B²=3, AB=−BA. In [the split dictionary](https://app.slack.com/archives/C0CR5PHT4LR/p1797049649617579) take A=[[0,−2],[1,0]], B=[[1,2],[1,−1]]. The intrinsic order R=Z[I,A,B,AB] has index 24 in M₂(Z), with quotient Z/2⊕Z/12. The two bad primes do *different* things: 2 obstructs any intrinsic rank-one idempotent, while at 3 the projectors exist but a reversible exchange of their lines does not.

## Exact congruence lattice

For M=[[a,b],[c,d]], the coefficients in I,A,B,AB satisfy
```
 x_0=(a+d)/2,        x_A=(2c−b)/4,
 x_B+x_AB=(b+2c)/4, x_AB=(b+2c−2a+2d)/12.
```
Hence membership is exactly
```
 a+d≡0 mod 2,    b+2c≡0 mod 4,    b+2c−2a+2d≡0 mod 3.
```
In the last congruence the modulus-4 part was already forced by the first two. The independent 2-primary constraints give Z/2⊕Z/4, and the 3-primary constraint gives Z/3. In particular the order is maximal at all other primes. At 2 its reduction *inside the ambient matrix ring* is span(I,A), with A²=0 mod 2. It therefore has no nontrivial idempotent mod 2, and no nontrivial idempotent over Z₂: an idempotent congruent to 0 is divisible by every 2-power by iteration, and the same holds for 1−e if it reduces to 1. An integral decomposition of the ambient matrix module need not be seen by the intrinsic selected moves.

## The three-adic read does not require dividing by three to get projectors

The first choice D=(1−A)B/3 gives useful diagonal projectors but seems to require inverting 3 in the intrinsic order. There is a better choice:
```
 D'=A+B,           (D')²=1,          e_±=(1±D')/2.
```
These projectors need only invert 2, and the denominator 2 is unavoidable by the preceding argument. In the integral eigenbasis (1,1),(0,1) of D', one has
```
 D'=diag(1,−1),          A=[[-2,−2],[3,2]].
```
Therefore R[1/2] is exactly the order
```
  [[Z[1/2], Z[1/2]], [3Z[1/2], Z[1/2]]].
```
Indeed the projectors isolate the entries of A; the upper one is a unit after inverting 2 and the lower has exact 3-content. Conversely A and B=D'−A lie in the displayed order. At 3 it is triangular modulo 3. No unit inside it swaps the two projector lines: an off-diagonal exchange would have determinant divisible by 3. A round trip between the two lines necessarily carries a factor 3, and that factor is attained by the two elementary off-diagonal entries. Thus the prime-three obstruction belongs to transport, not to choosing the charts. This is an exact result for the universal coefficient order of the signed maps, not a claim that every realized Tate lattice has no further structure.
