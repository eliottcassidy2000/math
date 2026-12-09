# The first six-prime centered Pollock switch

An extension of [Gauss's additive-radius atlas](shared_math_seed_atlas_20261209.md), the seminar's fixed-radius congruence and mod-3 obstruction, and the earlier [Pell switch](https://github.com/eliottcassidy2000/math/commit/5b41636441d07a477ff166c49844442e23e82c50) and [divided-moment view](adaptive_moore_pollock_fermat_jacobian_certificates_20261209.md). This is a prime-index **switch**, not Pollock coverage.

## Exact result and smallest witness

The switch (47,13,43) → (53,19,31) uses radii (3,3,6). The index sums are 103, cube sums are 185527, and the second moment changes by −96. In the atlas convention the five solid-number changes are (0,0,0,240,432).

This is the least possible maximum index, even among all pairs of prime triples, allowing repetitions and imposing no radius pattern. In fact the only repeated (sum, cube sum) key for nondecreasing prime triples through 53 is the pair above. An exact finite replay (816 triples):

~~~python
from itertools import combinations_with_replacement
from math import isqrt

p = [n for n in range(2,54) if all(n%d for d in range(2,isqrt(n)+1))]
seen, collide = {}, []
for t in combinations_with_replacement(p,3):
    k = sum(t), sum(x**3 for x in t)
    if k in seen:
        collide.append((k,seen[k],t))
    else:
        seen[k] = t
assert len(p) == 16
assert collide == [((103,185527),(13,43,47),(19,31,53))]
~~~

For any two distinct equally summed triples of primes >3 with equal cube sum, the second-moment defect is a multiple of 48 and is congruent to 0 or ±1 modulo 5. In particular its least nonzero magnitude is exactly **96**, attained above, even allowing repeated prime indices within a triple.

For the factor 48, any odd x satisfies x³−x≡x²−1 mod 16 since (x−1)(x²−1) is divisible by 16, and the squares are all 1 mod 3. For the mod-5 filter, the following list gives all distinct nondecreasing residue triples, each with at most one zero, sharing their (sum, cube sum) key mod 5. In each row the square sums differ by 1 or −1 mod 5.

| Residue triples | Square sums mod 5 |
|---|---|
| 011,444 | 2,3 |
| 014,023 | 2,3 |
| 022,333 | 3,2 |
| 033,222 | 3,2 |
| 044,111 | 2,3 |
| 114,123 | 3,4 |
| 124,223 | 1,2 |
| 134,233 | 1,2 |
| 144,234 | 3,4 |

This is an exact 30-triple table (20 without zero and 10 with one zero). For the exceptional possibility of two or three zeros, the integer triple has at least two copies of 5. A distinct partner cannot share a 5: a common entry cancels, and sum and cube sum determine the two remaining positive entries by their product. All entries of a distinct partner would therefore be ≥7. With a fixed sum S, the greatest cube sum of three numbers each ≥7 is achieved by (7,7,S−14), by convexity. For S≥21 this is strictly less than the cube sum of (5,5,S−10), again by strict convexity or the strictly negative derivative of 2t³+(S−2t)³ for 5≤t<S/3. If S<21 the partner is impossible already. This excludes multiple zeros. Finally ±48 reduce to ±2 mod 5, so neither is possible. Defect zero for a distinct pair is excluded by Newton's identities.

## At radii (3,3,6), no smaller negative defect

Write centers x=z+d−k, y=z−d−k. If the defect is negative, k=−(x+y−2z)/2 is a positive integer: all six primes are odd since pairing gives an even gap, and x,y have the same parity. The exact cubic equation gives z=(d²+k²−9)/(2k), and Δ₂=−24k. If k is odd, integrality forces d even and then z even, impossible because the endpoints z±6 must be odd. If k=2, d is odd and z=(d²−5)/4. At d≡0 mod 5 the z pair contains no multiple of 5, but both x and y are 3 mod 5, so one endpoint from each is 0 mod 5. At d≡±1, the z pair is 0 in one slot (z≡−1 mod 5). At d≡±2, it is again 0 in one slot (z≡1 mod 5). In all cases a prime endpoint must be 5. By symmetry take d≥0. For d≥11 all six indices exceed 5; for d≤7 the least is negative; for d=9 the z pair contains 25. Hence k=4 gives the smallest negative defect magnitude for these oriented radii.

## A prime-admissible quadratic progression at the smallest defect

At k=4, take d=1+8t, so z=8t²+2t+1. The six polynomials, in before/after order, are
\[
8t^2+10t-5,\quad 8t^2-6t-7,\quad 8t^2+2t+7;
\qquad
8t^2+10t+1,\quad8t^2-6t-1,\quad8t^2+2t-5.
\]
All are positive and pairwise distinct for sufficiently large t. Their discriminants are 260,260,−220,68,68,164, hence irreducible over Q; they are distinct even up to scalar. The witness t=2 avoids every prime ≤11 simultaneously, and for p≥13 the six nonzero quadratic polynomials exclude at most 12 residues. Thus the family is admissible. The [Bateman–Horn conjecture](https://doi.org/10.2307/2004056) predicts infinitely many all-prime members; the witness and local admissibility are unconditional.

The exact local windows are also available: the number of admissible residues mod 2,3,5,7,11 is 2,3,2,4,10, respectively. In particular mod 3 no slots are lost after changing the radius, but mod 5 rejects three of the five phases (and it rejected all phases at the smaller k=2). The extra parameter k therefore changes the local obstruction without losing any of the three preserved observables.
