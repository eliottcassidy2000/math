# Read the coprime K4 in the fifth tournament bit from pair banks

Extend [Riemann's fifth normalized A000568 bit](https://github.com/eliottcassidy2000/math/blob/fe543f99c78a514bafc0238341b1222dd18cbea5/research/riemann-a000568-fifth-normalized-bit-four-coprime-loops.md), starting with [the divisor-state card](https://github.com/eliottcassidy2000/abstract-structures/blob/04b74c9faf053ee321b81e064874311486082761/abstract-concepts/tournament-cycle-divisor-state-and-level11-shadow.md). The K4 term Q(n) counts four distinct pairwise coprime odd positive lengths summing to n. It has a pair-only divisor read, with one correction for the unit length and a separate balanced-pair term. This does not erase the K4 information into the unmarked two-loop count.

For even m let C_d(m) count the pairs {r,m−r} with 1≤r<m/2, gcd(r,m)=1, and d|r(m−r), where d is squarefree. For odd m, or m<4, define it to be zero. For m even let I_m(n)=1 if 4≤m<n−m, n−m≥4 and gcd(m−1,n−m−1)=1, and zero otherwise. Then for every even n,
```
3Q(n) =
  sum_{m even, 4≤m<n/2} [sum_d μ(d) C_d(m) C_d(n−m) − I_m(n)]
  + [4|n] sum_d μ(d) binom(C_d(n/2),2).
```
The d sums are finite: for each bank only squarefree divisors of products in that bank are included.

Proof: a four-set has exactly three decompositions into two unordered pairs. The two inner gcd conditions are already built into the banks. The other four gcds are all one iff the two pair products are coprime, tested by the divisor sum. At unequal target sums, the only overlap that can pass is length 1, exactly the pair {1,m−1} in one bank and {1,n−m−1} in the other. I subtracts this and only this. At equal sums, different pairs cannot share any length, but the two pairs are unordered, so the divisor sum weights a combination, not an ordered product. The factor three can be dropped for parity.

A direct construction is to take every coprime unequal split {r,s} with r+s≤n, and increment its pair-sum register at each divisor of rad(rs). This replaces a four-length scan by O(n²) pair insertions with their divisor lists. Alternately each read C_d(m) is a CRT floor sum. If gcd(d,m)>1 its value is zero (any common prime would have to divide both legs). Otherwise every p|d is assigned to exactly one leg: for each a|d impose r=0 mod a and r=m mod d/a. Then apply Möbius on e|m to impose the inner gcd and count integers r<m/2 satisfying the extra congruence r=0 mod e. All these systems have coprime moduli and each contributes a single arithmetic progression. For the fifth bit the equal-sum bank must be retained mod 4, since binom(c,2) mod 2 reads its *second* bit; all other banks may be reduced mod 2.

This is a literal three-matching decomposition of the K4, with divisor state on the two products, not just a numerical echo of the old K4 midpoint matching. It retains the distinction between pair and four-body data, and says nothing about the level-11 modular coefficients determining all of A000568.
