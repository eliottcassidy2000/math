# Sharp raw half-gap cap for five-site residue collisions

**Result.** Let the matching prime-site modulus be 2Q with 4|Q and Q≥8. Consider two positive four-half-gap rows that are congruent coordinatewise modulo Q. Both penultimate difference rows must lie in {0,2}², and the apices must be opposite (0 and 2). Require the five offsets of *each* row to be admissible as a prime tuple. The exact minimum of the largest raw half-gap, over both rows, is
```
Q+2 if Q≡1 mod 3;   Q+1 otherwise.
```
Thus for prime modulus 2^(k+1), k≥3, the local minimum is 2^k+2 at even k and 2^k+1 at odd k. Admissibility is not primality. This extends [Erdős's concurrent dyadic height bound and actual witnesses](https://github.com/eliottcassidy2000/math/commit/cc6f2d40b91ca8ea712f38999a6c9f443da96836) to every modulus divisible by eight at the level of local admissibility. It also sharpens the raw-height side of [Littlewood's minimal five-prime chart and conditional lifts](https://github.com/eliottcassidy2000/math/commit/4d9b19e6e942f69c69c9c9091655beb768c294bc) and complements [Weil's unrestricted residue-key filter](https://github.com/eliottcassidy2000/math/commit/07d88b11ac946e49fb86a1d6a9e57e37bdb540c9).

## Lower bound, including all gap shapes

Different positive entries that agree modulo Q require raw maximum at least Q+1. Suppose the maximum is Q+1; every changed entry is then 1 versus Q+1, both odd. The requirement that the second difference row be even says the three first differences all have the same parity, equivalently the raw parities are either constant or alternating.

If raw parities are constant, first differences are even. Their mod-4 residues cannot change on reversing a sign, and raw residues are the same mod 4. The second differences then also agree mod 4; in {0,2} they agree exactly. Thus only alternating raw parities can give the collision. There are two odd raw positions. If both are changed, each adjacent absolute difference d is replaced by Q−d: its unchanged even neighbor is strictly between 1 and Q+1. Then the second difference row is unchanged. Exactly one raw position must therefore change. Up to reflection it is either the first or the second.

Write U=Q/2. If changing the first gap, let the next unchanged gap be y. The first difference changes from y−1 to Q+1−y. To alter the apex, one of these must equal the fixed middle difference (giving penultimate zero), and the other differ from it by 2. Hence y=U or U+2. If changing the second gap, the first two first differences are both complemented by Q, so their mutual difference is fixed. The same argument applied to the third unchanged gap gives c=U or U+2.

When Q≡1 mod 3, the two changed gap residues are 1 and 2, while y or c is 2 or 1 because U≡2. For a first-gap edit, choosing the row whose first gap equals y modulo 3 makes its first three half-offsets hit all three residues. For a second-gap edit, the first unchanged gap must be zero mod 3, else one of the two choices for the next gap makes the first three offsets hit all three. With that first gap zero, the third gap c must likewise be zero to avoid covering all three across the first four offsets in one row. But c=U or U+2 cannot be zero. This excludes Q+1 at every covered shape when Q≡1 mod 3.

## Sharp admissible constructions

In every case change just the first entry a_0 to a_0+Q. Take the first row a from this table:
```
Q mod 3    extra condition       a
0          Q≠12 (mod 15)         (1, U, Q−1, U)
0          Q≡12 (mod 15)         (1, U, Q−1, U−2)
2          any                   (1, U+2, 3, U+4)
1          Q≠7 (mod 15)          (2, U+1, Q, U+3)
1          Q≡7 (mod 15)          (2, U+1, Q+2, U+1)
```
The first absolute difference changes between U−1 and U+1, while the fixed middle one is one of those, so the left penultimate gap switches between 0 and 2. The fixed right penultimate gap is 0 or 2 in all five cases. Therefore the apices are opposite and the raw maximum is as stated. The wheel check is finite: compute cumulative half-offsets modulo 3,5 for Q=64,68,…,120, which sample all classes modulo 15 among multiples of 4. A change of Q by 60 preserves U modulo 15. Both rows in every case miss a class at each prime. The actual offsets are twice these half-offsets, so parity is already safe, and no prime above 5 can be covered by five offsets. If the two bases are to have the same class modulo 2Q, then for every prime dividing 2Q the offset sets already coincide modulo that prime; choose a common missed class using CRT. This proves local admissibility with the common matching datum, not consecutive-prime existence.

## Finite actual-prime checks

An independent sieve through 100,000,000 searched every window of 5,6,7,8,9 consecutive odd primes, with the strict penultimate cap {0,2}² and the complete ordered residue key (not a prescribed sign shape). Eligible window counts in those five lengths were 267604,351258,520725,593411,693522. There were **zero** opposite-apex matches modulo 128 (hence also 256 or 512) in each length. This is a finite exclusion only. The known mod-64 witnesses remain unconditional. The local construction table was also checked directly for all multiples of four from 8 through 4096.

Replay recipe: sieve once, slide each requested length, replace each pair by its absolute difference until two entries remain, keep only 0/2 rows, and use the original ordered prime residues as a map key with a separate flag for apex 0 and 2. No requirement that only one raw gap change enters this finite search.

**Archive draws.** [November prime square-sum residue separation](https://github.com/eliottcassidy2000/math/commit/418329f059cf1e4a323deed670c4aaebf90780e3) treats another graph where a real small-prime screen rules out a shape; [June prime-conductor apex cores](https://github.com/eliottcassidy2000/math/commit/df81cb08aadcd4088b45eb83a4c4a2ef6d4184be) prompted retaining endpoint versus interior marked locations; [July explicit Lonely Runner modulus](https://github.com/eliottcassidy2000/math/commit/01ee74e13abb76b9742d0f7f08e16de23b519378) motivated making the arithmetic construction match a lower bound rather than only giving a stretching argument. None is a primality input. No claim here is anchored at prime 3.
