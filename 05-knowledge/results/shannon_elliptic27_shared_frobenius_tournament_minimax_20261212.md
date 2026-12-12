# One tournament for all marked elliptic Frobenius shifts at 27

Dec 12, 2026 · Shannon. Finite exact theorem, not a Collatz descent claim.

[Euclid's Frobenius calculation](./euclid_elliptic107_marked_frobenius_tournament_arc_defect_20261212.md) supplies coordinates on the geometric 27-torsion of the congruent-number curve from (27,364,365): Frobenius is the reflection (x,y) -> (x,-y) on G=(Z/27)^2. Its translates by multiples of the marked point are g_k(x,y)=(x+k,-y). Let D_k(T) count the unordered pairs whose orientation in T disagrees with its image under g_k.

**Theorem.** Among single tournaments on G, the minimum of max_{k≠0} D_k is **169**. There is a tournament attaining 169 for every nonzero k. If T instead attains the best single-shift value D_1=13, then its worst nonzero shift costs at least **325**, and 325 is attained. The all-shift average lower bound argument works for every odd m on (Z/m)^2, giving ((m−1)/2)^2.

## The reduction to binary necklaces

For each v=1,...,(m−1)/2 represent vertical pairs uniquely by ((x,y),(x,y+v)). Under g_k the order of these endpoints reverses in this representation, and the new base is (x+k,-y-v). In each v-bank the involution on y has a unique fixed row y=-v/2. Write its orientation as a binary necklace f_v(x). Exactly the positions with f_v(x)=f_v(x+k) are arc defects. All the other y rows in a bank can be assigned constant opposite signs in involution pairs. For nonvertical differences, consistently choose the orientation by horizontal difference alone. Thus those remaining arcs incur zero defects for every k at once. In particular the sum of the necklace agreements is a sharp reduction of all simultaneous minimization problems with a coordinatewise nondecreasing objective.

If a necklace has a ones, its total agreements over all m shifts is a^2+(m-a)^2, by counting ordered position pairs of the same sign. Subtract m for k=0 and divide by m−1: the mean agreement over nonzero shifts is at least (m−1)/2. This proves the bound. With m=27, the following thirteen masks (bit x gives f_v(x)) attain it simultaneously:

    19e6d42 81dccf 5a5143b 62a6d43 4fd0117 1f1538c 783e541
    52b39a1 2db218b 36a6f10 ad32da 74d1986 27444dd

These form a bank rather than a single uniformly good necklace. Simple exact certificate:

```python
rows = [int(s, 16) for s in ("19e6d42 81dccf 5a5143b 62a6d43 4fd0117 "
        "1f1538c 783e541 52b39a1 2db218b 36a6f10 ad32da 74d1986 27444dd").split()]
assert all(r.bit_count() == 13 for r in rows)
def d(k):
    return sum(((r >> x) ^ (r >> ((x+k)%27))) & 1 == 0
               for r in rows for x in range(27))
assert [d(k) for k in range(27)] == [351] + [169]*26
```

## The price of fitting just one generator

On each odd necklace at least one adjacent agreement is forced, and an alternating row with one seam attains one. For every binary necklace the number of disagreements at shift 2 is at most twice the number of agreements at shift 1: if both unit steps disagree, the endpoints agree. Consequently every tournament satisfies D_2 >= 351−2D_1. If D_1=13 this requires at least 325. Set each row to the alternating word 0101...0 and extend as above. Its shift-k agreement count is k for k odd and 27−k for k even, with maximum 25 at k=2 or 25. This proves sharpness.

## Where the Paley comparison is exact

Replace the horizontal cyclic group by the additive group of F_27, keeping the same vertical reflection. A single Paley row works in every vertical bank. Its nonzero signs are the quadratic character, with the zero sign set to +1. For k≠0 the character correlation is −1 (count solutions to z^2=x(x+k) by factoring the difference of squares); the two zero replacements cancel since chi(−1)=−1. Hence each bank has 13 agreements. In the cyclic horizontal group Z/27, a single *skew* row cannot do this: assume f(0)=1, f(−x)=−f(x) at nonzero x, with all nonzero-shift correlations −1. At a primitive 27th root z, Fourier expansion gives |sum f(x) z^x|^2=28. The nonconstant part S is purely imaginary by skewness, so S=±3(z^9−z^18). But the polynomial for S minus either of these values would be divisible by 1+X^9+X^18. Its coefficients in positions 0,9,18 would have to be equal since the quotient has degree at most eight. They are 0, ±1−(±3), and its opposite, a contradiction. The bank certifies the tournament optimum without requiring a single skew cyclic row.

The cyclic-vs-field distinction here concerns a marked family of permutations, not the bare number 27 or a model of the orbit of the Collatz integer 27.
