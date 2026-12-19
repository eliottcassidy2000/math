# A pinned span bounds the apex for arbitrary comparison signs

The [signed inverse lift](https://github.com/eliottcassidy2000/math/blob/b241846a9f6e0f4fc9c5924f3a2a726a4e005017/research/gilbreath-full-signed-triangle-integral-lift.md) leaves a free translate at each row. If instead the top is strictly increasing and its span is fixed at H, there is a sign-independent obstruction. For a length n≥3 top row with every comparison strict and positive apex A,
```
H ≥ A+n−1.
```
A stronger strict bound is proved below, and the weak-comparison behavior is different. There is also an exact span congruence when n−1 is a power of two. Both results can be used before assigning any comparison signs.

## Height

The first difference row consists of n−1 positive integers b_i with sum H. Every subsequent entry is positive. For any positive adjacent inputs u,v, the absolute difference is at most max(u,v)−1. Consequently the maximum loses at least one per layer for the remaining n−2 layers, so max b_i≥A+n−2. Adding the n−2 other entries gives in fact the stronger strict bound
```
H ≥ A+2n−4.
```
At n=3 equality is attained by b=(A+1,1). At every n≥4 equality in the strict bound is impossible: it would require just one first-row gap A+n−2 and all other gaps 1. For n≥5 two of the 1s must be adjacent. At n=4 they must flank the large gap, yielding two equal second differences. Thus H≥A+2n−3 for n≥4. For n=4 this is sharp: first-row gaps (2,1,A+2) yield second differences (1,A+1) and apex A. If even the top is only nondecreasing, H≥A is sharp by placing A in the first gap and making all others zero. If the top is strictly increasing but lower equalities may occur, b=(A+1,1,...,1) gives H=A+n−1 and apex A. This is optimal: a nonzero apex with all first-row entries equal is impossible, and otherwise the second difference-row maximum is at most max b_i−1, so max b_i≥A+1. This last construction accounts for the initial bound's natural weak version, not strict attainability.

## Parity

Reducing the top row x modulo two, the apex is the XOR of x_i at binomial positions odd in row n−1. When n=2^j every binomial coefficient in that row is odd, so the apex is the XOR of every top bit. This is not, in general, the span parity. The exact span congruence is instead when n−1 is a power of two: only the two end coefficients survive and A≡x_(n−1)−x_0=H mod 2. This latter statement applies even without strictness. For other lengths the parity of the top entries at the additional binomial positions must also be retained.

The point of the pinned row is that the apex is no longer an arbitrary integer in its residue class. The envelope is a necessary condition, not a sufficient condition for prescribed signs, and does not model consecutive primes.
