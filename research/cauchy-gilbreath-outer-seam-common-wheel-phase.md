# The outer seam has a sharp common-prime-phase obstruction

This specializes the [prime-wheel complement identity](https://github.com/eliottcassidy2000/math/blob/b21f6943239d587aee2c7881b1183d452b6dbe8a/research/cauchy-gilbreath-one-missing-cell-domino-wheel.md) to the first doubled index, and distinguishes *each lift separately* from *both at one phase*. It is a converse to the behavior in [Weil's full four-lift fixed-phase example](https://github.com/eliottcassidy2000/math/blob/df68d2c7e64600d46c0798d6e388b51a7f0cbfdf/research/weil-gilbreath-full-four-lift-fibre-minimum-slope-common-wheel.md). The obstruction concerns a prime wheel, not the boundary at the prime 2.

Use N=2k−1, k>=3, with the doubled index j=1. The two tapes are indexed by the choice u=b_1 in {0,1}; b_0=0 and b_i=1−(i mod 2) for 2<=i<N. Let p_i=P+2(si+e b_i), with e=±1 and s>=2. For an odd prime p and s nonzero mod p, put y=e/(2s) in F_p. Divide the index classes by two, and let C_h be the complement of the index classes of color h. The allowed normalized starting classes are counted by `C_0 intersect (C_1+y)`. Having a single phase valid for *both lifts* is equivalent to computing the complements for the union of their index classes, that is, allowing both colors at i=1.

## Exact classification by prime

* If p divides s, both lifts share their same at-most-two residue classes, so there is a common allowable phase. If p<k and p does not divide s, color one already has p consecutive step-two positions, so neither lift has an allowable phase.
* For k<=p<=2k−3 and s nonzero mod p, write m=(p+1)/2. Then the allowed y for option u are exactly the integer interval `[k−m, m−1+p−k+u]` in [1,p−1]. The common-phase interval is exactly the u=0 interval. It has 2(p−k)+1 nonzero inverse slopes; the other lift has one more.
* At p=2k−1 (when prime), each lift alone permits **every** slope. But both share a phase iff y is not −1, equivalently iff `2s ≠ −e (mod p)` (s=0 is also allowed). When `2s = −e`, each lift has exactly one permissible starting class, and the two classes are different.
* For larger odd primes p, even the union of both marked lists has fewer than p offsets, so there is always a common phase.

Proof: before division by two, the color-zero indices are {0} plus the odd indices 1,3,...,2k−3 (omit 1 in option u=1); color one comprises the even indices 2,4,...,2k−2 (include 1 in option u=1). After division, for k<=p<=2k−3 the point m=(p+1)/2 duplicates an even-rail class, while the odd-rail interval wraps through 0. Thus C_0=[k−m,m−1+u] and C_1=[k−p,0] cyclically. Subtracting intervals proves both claims, since their union uses the u=0 color-zero set and the u=1 color-one set, and the latter equals the u=0 color-one set. At p=N there is no wrap: option 0 has complements [1,k−1] and [k,p]; option 1 has [1,k] and [k+1,p], with endpoint p read as 0. In either option their difference contains every nonzero class. For the union the complements are [1,k−1] and [k+1,p], whose difference is exactly [1,p−2]. When y=−1, translating either C_1 intersects its C_0 at one point, and these points differ. This proves the classification.

## Actual five-prime obstruction and arbitrary prime widths conditionally

At k=3, s=2, e=1, the two lifts are the actual consecutive-prime windows
```
u=0: 19,23,29,31,37     offsets 0,4,10,12,18    row 10
u=1: 61,67,71,73,79     offsets 0,6,10,12,18    row 01
```
Trial division on both complete intervals verifies the windows. They have identical unmarked two-column boards and drift. For starts larger than 5, the first lift must start at 4 mod 5 and the second at 1 mod 5; there is no common phase. Thus distinguishing the selected lift via a small-prime phase sometimes works perfectly, unlike the earlier example where it carried no information.

More generally, for any prime N=2k−1 choose s divisible by all odd primes below N and satisfying 2s=−e mod N, possible by CRT. Both lifts are individually admissible at every prime, but no representative phase mod N works for both. With each lift kept in its own unique phase, choose a separate prime guard for every omitted odd site as in the general wheel construction. Dickson would then give infinitely many actual consecutive blocks for both lifts, individually but in disjoint mod-N phases. No simultaneous primality theorem is asserted.

The complete classification was checked against direct residue occupancy on 8,933 triples (k,p,s), k=3..35, e=1 and all odd primes p<=2k+3, for both lifts individually and their union. The e=−1 check is redundant by negating both s and the tested offset classes.
