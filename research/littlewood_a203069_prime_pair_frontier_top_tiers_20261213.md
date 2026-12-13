# Exact prime-pair prices in the top two fixed-rank coverage tiers

Count **unordered repair pairs** with prime sum, not records of (XOR difference, distinct prime sum). For each fixed odd XOR difference the leading prime-pair coefficient, in units q/log q, is one: [the multiplicity correction](https://github.com/eliottcassidy2000/math/commit/6075677e1bebcb36852cd5faf30ef8563364c55e) shows why its digit weight cancels. We minimize along subsequences of dyadic widths with limiting coverage at least α. The following is not an every-width construction.

For r≥2 the sharp subsequential coefficient is:
- **2^(r−1)** if 1−2^(−r+1)<α≤1−2^(−r).
- **2^(r−2)** if 1−2^(−r+2)<α≤1−2^(−r+1).
- **0** if α=0 (use an even kernel).

Thus for rank two this gives the entire subsequential frontier: one for 0<α≤1/2 and two for 1/2<α≤3/4. At rank three the coefficient is two for 1/2<α≤3/4 and four for 3/4<α≤7/8. The lower tier 0<α≤1/2 at rank three is not closed here.

## Lower bound

Let d_i=2^i−1. For a moving kernel K, the limiting actual-step coverage is computed by the weights 2^(−i) of its prefix differences [up to o(1)](https://github.com/eliottcassidy2000/math/commit/91737ce28cf1f0f4bfff366ce0093fe37fdc6888). Choose a subsequence realizing the liminf and stabilize membership of each fixed prefix diagonally. If t prefixes survive, coverage is at most 1−2^(−t) (the sum of the first t weights). Their span has 2^(t−1) fixed odd masks when t>0. Each pays coefficient one by the fixed-progression prime number theorem and the exact multiplicity. The two coverage tiers therefore force at least r−1 and r prefixes, respectively.

## One extra direction can be entirely prime-free

Let S be any fixed low-bit subspace, and choose h so that all masks of S are strictly below 2^(h−1). At width q=2^N (>2^h), adjoin the even mask T_N=2^N−2^h. For an odd b∈S, the high bits of T_N XOR b are all ones. The candidate sums on that difference are therefore exactly
```
2^N + C,  C = b+2−2^h+2a,
       a a submask of (2^h−1) XOR b .
```
The set of C is finite, independent of N, and all C are odd. Choose N0 so large that every 2^N0+C is odd and exceeds one. Choose one prime divisor p_C of each and let L be the least common multiple of their orders of 2. All sufficiently large N≡N0 mod L retain these as **proper** divisors. Thus every odd difference in the entire coset T_N+S contributes exactly zero prime-sum pairs along the subsequence. No mask in that coset is a prefix (a zero bit below h separates S from the high tail). This preserves the limiting actual coverage exactly, with no new prime-pair cost.

For the upper tier take the fixed span of the first r prefixes. For the second tier take the first r−1 prefixes and this tail direction. More generally any exact dyadic coverage with r−1 nonzero binary digits attains coefficient 2^(r−2) along a subsequence, and an exact coverage with r digits attains 2^(r−1). If only t<r−1 are needed, fill to r−1 with fixed even masks (leaving prefix gaps) and use the same tail; this gives the upper bound 2^(r−2) but does not match the lower bound 2^(t−1).

The separate [factorized binary-rounding frontier](https://github.com/eliottcassidy2000/math/commit/250bad9790e98ef8492b8d7d137eccd134cffde5) concerns **records**, and is unaffected. The 64-row optimum remains 224 repairs.
