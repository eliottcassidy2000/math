# No 80-gap depth-six affine run below 4×10^18

An **affine tape** here has full even gaps
```
g_j = u + (v−u) b_(j mod 8) + a floor(j/8)
```
where 0<u<v are even, a is a nonzero even integer, and the little-endian eight-bit mask b has XOR one on each parity quartet. Allow either sign of a. The [gap-100 theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/81cfcc548fd33ff07e62fdf9d8a204ba8930938e/abstract-concepts/gilbreath-depth-six-affine-drift-gap100-wheel.md) treated a much smaller physical gap cap; the [fixed-tape endpoint study](https://github.com/eliottcassidy2000/math/blob/ec13a9afde23dd1966fe1c357059c5ebd0720cbd/research/fermat-gilbreath-affine-prime-endpoints-splitting-clock.md) bounds prime endpoints without assuming consecutivity.

**Result:** No 80 consecutive gaps of actual primes below 4×10^18 form such a tape. At physical gap cap 1,476, the exact *local* wheel maximum is 84 gaps; the only locally admissible tapes at 80 gaps are a forward tape and its reversal. Both have no all-prime realization in the tested height range, even without requiring consecutivity once the physical cap is imposed (for starts above 180).

## 1. Shape reduction and exact local census

[Oliveira e Silva, Herzog and Pardi's exhaustive prime-gap table](https://sweet.ua.pt/tos/gaps.html) gives maximum 1,476 in the range. If p does not divide the drift, normalize the drift to one modulo p by scaling the prime addresses. Exhaustively test the 64 masks, the two gap residues in F_p, and the nonzero initial residue. The 3-wheel then permits at most 9 gaps, and the 5-wheel at most 23 (rechecked directly); hence 30 divides a for any 80-gap candidate above 5.

The first 80 gaps have ten full blocks. Both heights occur in each block. Set d=|a| and w=9d. Enumerate positive even x<y≤1476−w; use (u,v)=(x,y) for positive drift and (u,v)=(x+w,y+w) for negative drift. All physical-cap candidates are included. For each shape first require that cumulative offsets through index 8p−1 omit a residue at p=3,5,7. This screen leaves 2,339 candidates for each sign. Then test every prefix's offsets mod each prime p at most the number of endpoints. Larger primes cannot see every residue. The small-wheel screen can be implemented by a table indexed by (mask,a mod p,u mod p,v mod p).

| length | all-prime locally admissible parameter tuples (a,u,v,mask) |
|---:|:---|
| 80–83 | (30,12,918,232) and (−30,282,1188,23) |
| 84 | (30,12,918,232) |
| 85 | none |

The two 80-gap words have the same span 48,000 and reverse one another. For the unique 84-gap survivor the span is 50,154; its next step is vetoed at 19. The census checks complete prefixes, not only the existence of full-period surviving residues at a fixed set of primes.

## 2. Exact start lift excludes both 80-gap words

Let S contain the 81 cumulative offsets of one such word, including zero. At each p keep exactly the residues a for which a+S avoids zero modulo p. CRT through prime 47 gives 329,472 classes for each word, modulo 614,889,782,588,491,410. Lift each to starts 180<A≤4·10^18−48,000 and test the other small primes. This is an exact bounded range, not a prime-tuple density estimate.

The positive word has one remaining start after 107, namely 1,761,552,671,901,422,137; 109 then vetoes it. For the negative word there is one left after 101 and none after 103. For the positive word's 84-gap extension the same surviving start after 107 has the explicit composite endpoint A+45,624, divisible by 109.

A start at or below 180 also cannot give 80 actual consecutive gaps of this form: all of its first 80 consecutive gaps end below 700, by the elementary sieve to 700. In either drift direction even the smallest possible span of ten complete blocks is 8·Σ_(j=0)^9 (2+2j)=880. The low-start exclusion here specifically uses consecutivity. Thus actual consecutive-prime runs in the verified range have **at most 79** such affine gaps. This does not give 79 as an attained bound or exclude these patterns above 4×10^18.

## Replay for the physical lift

```text
offset[0] = 0
for j in 0..79: offset[j+1] = offset[j] + g_j
allowed(p) = {r in 0..p−1 : every (r+offset[j]) mod p is nonzero}
R = {0}; M = 1
for p <= 47 prime:
    inv = inverse(M modulo p)
    R = {r + M*((t−r)*inv mod p) : r in R, t in allowed(p)}
    M = M*p
for r in R:
    for A = r, r+M, ... <= 4*10^18−48000:
        if A > 180: reject if any prime 47 < p <= 109 has A mod p outside allowed(p)
```

All CRT lifts and tests use arbitrary-precision integers. This transfers an entire affine family, not only its minimum-height tape, to a finite bound for actual consecutive primes. It does not control nonaffine near-range runs or the Gilbreath leading wall.
