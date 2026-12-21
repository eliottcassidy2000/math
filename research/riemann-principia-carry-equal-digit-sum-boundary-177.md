# Equal digit sums close the ternary carry boundary until moment 177

This is a marked version of [Euler's first-resonance computation](https://github.com/eliottcassidy2000/math/blob/4a60326b9ca41d6de10266c07d8e3084f13bab92/research/principia-zero-trace-carry-moment-resonance-32-41.md) for the [Principia 81/64 subsystem](https://github.com/PrincipiaMathOrg/collatz/blob/main/RESEARCH_NOTES.md). Match the total signed digit sum of the m input words on each side, in addition to their carry moment. Then **modulo 81^L equality is exactly integer equality at every depth for m≤176**. The first separating moment is **177**. This is about unrestricted words with an extra mark, not the pinned orbit count on the zero trace.

Use Euler's differences d_i∈[-2m,2m] and carry states d_i=64u_i−81u_(i−1), with u_(L−1)=0. Modulo 81^L equality is equivalent to the integral carry chain, read from the right; integer equality imposes u_(−1)=0. The total digit-sum mark supplies the extra equation

    0 = Σ d_i = −17 Σ_(i=0)^(L−2) u_i − 81u_(−1).

Since gcd(17,81)=1, the left boundary is a multiple of 17. A nonzero boundary forces a first passage, moving from right to left, from absolute value ≤16 to absolute value ≥17. Its digit has absolute value at least 81·17−64·16=353. This is impossible for m≤176.

At m=177, start from the left boundary u_(−1)=17. Place interior carries 16,15,…,1,0, then 217 copies of −1, and finally the right boundary 0. The interior sum is 136−217=−81. The digit bound is 353, achieved on the first descending positive step. The remaining digits have absolute value no greater than this, since stepping from t+1 to t for 0≤t≤16 costs 81+17t, and the unit negative segment uses only −64, 17, and 81. Every digit difference in [−354,354] is realizable independently by two ordered m-tuples over {−1,0,1}. Thus this is a carry equality modulo 81^235, with identical total digit sums, that fails as an integer equality. The construction does not claim shortest depth at m=177.

At the earlier moment 41, the mark also explains the first nonzero *integer* trade with equal digit sums. Its three-state width makes the mark equivalent to a balance between +1 and −1 visits. The two signs cannot be adjacent. Both boundaries are zero, so a first balanced trade requires four digits; (64,−81,−64,81) attains it. The extra mark therefore removes the modular-only boundary without erasing genuinely balanced internal trades. This mirrors the archive distinction between matching the total Collatz halving budget and retaining the full endpoint address: the budget can close a particular boundary only when combined with an arithmetic limit on what the carry can cross.

## Shortest boundary at moment 177: depth 24

No state of absolute value 18 is reachable from zero: the first such step would cost at least 81·18−64·17=370>354. Thus the only possible nonzero left boundaries are ±17, and sign symmetry lets us use +17. From the right, track current carry u and the sum s of already visited interior carries. Begin with (0,0). For every v∈[-17,17] with |64u−81v|≤354, either use v as the boundary (accept at v=17 and s=−81), or move to (v,s+v). These finite layers give no acceptance through step 23, and accept at step 24. Replay:

```python
Q = {(0,0)}
for l in range(1,25):
    hit = any(s == -81 and abs(64*u-81*17) <= 354 for u,s in Q)
    assert hit == (l == 24)
    Q = {(v,s+v) for u,s in Q for v in range(-17,18)
         if abs(64*u-81*v) <= 354}
```

A shortest path, read from the right after the initial 0, is
```
-4,-7,-9,-11,-13,-14,-15,-16,-17,-17,-17,-17,-10,-4,1,4,7,9,11,13,14,15,16,17
```
The last 17 is not included in the sum s.

## Opposite boundary: the moment stays 32, but first depth becomes 12

Reverse the digit names and exchange 64 and 81 in the recurrence. Then d_i=81u_i−64u_(i−1), the right boundary is again zero, and matching digit sums requires 17s=64v at the left boundary v, with s the sum of the interior states. Before moment 32, |d|<64 prevents even the first walk away from 0. At moment 32, once a positive state is reached it cannot go to 0 or a negative state (the required digit would exceed 64), and sign symmetry permits nonnegative states throughout. The shortest accepted path from the right is
```
1,2,2,3,4,5,6,7,9,11,14,17
```
after the initial 0, with s=64 before the final boundary v=17. Exact recurrence replay:
```python
Q = {(0,0)}
for l in range(1,13):
    hit = False
    R = set()
    for u,s in Q:
        for v in range(max(0, (81*u-64+63)//64), (81*u+64)//64+1):
            hit |= v>0 and 17*s==64*v
            R.add((v,s+v))
    assert hit == (l==12)
    Q = R
```
So the equal-sum mark delays the first 64-adic boundary in *depth* but not in *moment*, unlike the 81-adic boundary where it changes both.
