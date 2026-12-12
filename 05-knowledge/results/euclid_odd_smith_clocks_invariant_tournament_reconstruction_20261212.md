# Invariant tournaments distinguish the 460-site odd Smith clocks at power 5

[Littlewood's odd Moore clocks](https://github.com/eliottcassidy2000/math/commit/0180add9648c223ef22aa184ec5022e49d2e7acd) have cycle lists
`(5,19,21,39,91,285)` and `(7,13,15,57,95,273)`. Their all-depth one-prime Smith readouts agree. An invariant-tournament count separates them at a single prime power, in fact at the first power of 5.

## Pair transport formula

Let a permutation of odd order have vertex cycle lengths l₁,…,lᵣ. The number of tournaments on its labeled sites invariant under the permutation is 2^B, where

$$
B=\sum_i (l_i-1)/2+\sum_{i<j}\gcd(l_i,l_j).
$$

An unordered-pair orbit gives one independent edge-direction choice because odd order prevents endpoint swaps. Within a vertex cycle the orbit is determined by the circular distance, giving (lᵢ−1)/2. For edges between two vertex cycles the diagonal action is simultaneous increment, giving gcd(lᵢ,lⱼ) orbits. Take a clock to power d by replacing each l with gcd(l,d) copies of l/gcd(l,d).

| d | First B(d) | Second B(d) |
|---:|---:|---:|
| 1 | 288 | 288 |
| 2 | 288 | 288 |
| 3 | 746 | 746 |
| 4 | 288 | 288 |
| 5 | 1004 | 644 |

Thus the unpowered tournament count still agrees; after five ticks the counts differ by a factor of 2³⁶⁰. This reads a quadratic interaction between pairs of cycles, rather than the additive cycle contributions of the one-prime Smith tests. For a simple check, C₂₇ by itself gives 2¹³ orientations; three C₉ cycles on the same number of sites give 2³⁹.

## The entire powered count reconstructs the odd clock

For fixed known site count n, the function B(d) for positive d determines the vertex cycle multiset of an odd-order permutation. Write c_l for the number of length-l cycles on unordered pairs. Then

$$
B(d)=\sum_l c_l\gcd(l,d)=\sum_{e\mid d}\varphi(e)\sum_{e\mid l}c_l .
$$

Divisor Möbius inversion recovers each sum over multiples of e, and descending subtraction recovers c_l. This needs only d up to max(n,⌊n²/4⌋), since within a single vertex cycle the pair periods are at most n, and across two cycles they are at most the product of their lengths.

Now the number of pairs fixed under the d-th power is the sum of l·c_l over l dividing d. It equals the binomial coefficient “f(d) choose 2,” where f(d) counts fixed vertices, because the odd-order action cannot swap the pair. If f(1) ≥ 2, its value is recovered exactly; every later f(d) is also at least two and recovered exactly. Otherwise f(1) is zero or one. Unless n≤1 (trivial), the least d with a positive pair count is the shortest nontrivial vertex cycle length. At that d, f(d) ≡ f(1) mod d, resolving the ambiguity. At all depths with zero pair count use f(d)=f(1) (a nontrivial cycle cannot contribute just one fixed vertex). Finally invert f(d)=Σ_{l|d} l·a_l to obtain the vertex cycle counts a_l.

This is a labeled fixed-structure count, not a classification of a tournament after all labels are forgotten. It needs odd order: with any even vertex cycle, the unpowered invariant count is zero.

Replay:
```python
from itertools import combinations
from math import gcd
pairs = [(5,19,21,39,91,285), (7,13,15,57,95,273)]
def exponent(a, d):
    c = [l//gcd(l,d) for l in a for _ in range(gcd(l,d))]
    return sum((l-1)//2 for l in c) + sum(gcd(l,m) for l,m in combinations(c,2))
assert [[exponent(a,d) for a in pairs] for d in range(1,6)] == [
    [288,288],[288,288],[746,746],[288,288],[1004,644]
]
```
