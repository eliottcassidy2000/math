# The fourth-moment bit at mod 32, with the first three moments exact

[The three-moment threshold](https://github.com/eliottcassidy2000/math/blob/55ba85fccd430ac764d26f21f095f0fbc520c313/research/ramanujan_roth_eight_slip_mixed_moments_table_free_lift_20261215.md) is nine entries. [The odd-count test](https://github.com/eliottcassidy2000/math/blob/c057afc1e5ee57a9f015870a0baf64c2d1e0a266/research/roth_dyadic_moment_parity_bank_analytic_seed_and_nine_threshold_20261215.md) notes that the fourth moment Q reads odd count h modulo 16. Here is the exact *next* bit for all mixed nine-entry packets, keeping (Z,W,U) prescribed to arbitrarily high precision.

Use b for the count of 3 mod 4 among the h odd entries, c for the count of 2 mod 4 among the 9−h even entries. The earlier moments impose
```
b ≡ (U−h)/2 mod 2,
c ≡ (W−h)/4 mod 2,
b+c ≡ (W−2U+h)/4 mod 4.
```
These formulas assume the fixed-h three-moment congruences. The fourth moment has the extra exact identity
```
Q − 4U ≡ −3h + 8b + 16c (mod 32).
```
Indeed x⁴−4x³ is invariant mod 32 under x→x+4, by binomial expansion. Its four values at residues 0,1,2,3 are 0,−3,16,5. So a lift within the chosen residue classes never changes this bit, even at arbitrary precision in the first three moments.

**Exact dichotomy at tape length nine, 1≤h≤8.** Both possible Q residues mod 32 over h mod 16 are attainable iff each shore admits two counts of its required parity differing by two. Equivalently, both choices are possible for h=3,4,5,6, and for h=2 or 7 when the two-entry shore has even count. Otherwise, the smaller shore's count is fixed and the formula determines exactly one Q residue.

Proof of sufficiency: the larger shore has size at least five and admits two *interior* counts, of whichever parity is required, differing by two. In the two-choice case, choose either of the two counts on the smaller shore and take the unique choice on the larger shore respecting b+c mod 4. Switching both changes b by two and changes Q mod 32 by sixteen. In the one-choice case, choose the required residue class of the larger count mod 4 between its two interior representatives. In either case the larger shore is split, so the seed has three occupied classes. The [three-variable unit-Jacobian chart](https://github.com/eliottcassidy2000/math/blob/a02829f46f54073339c38cc0cdf725e7447d4ae1/research/roth-mixed-parity-moments-table-free-seed-and-lift.md) lifts the first three moments exactly without changing Q mod 32. Conversely when a shore's count is fixed, the other is fixed mod 4, so the identity makes the fourth bit compulsory.

For example (Z,W,U)=(1,1,1) with Q≡17 mod 32 would force exactly one odd entry at length nine. That makes b=0 and c even, hence Q≡1 mod 32. The mod-16 test passes; the next bit fails. This is a local dyadic moment obstruction, not a test of which slots the released Roth recursion admits. The [divided-jet composition atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/f520c5304bd99d2ab957ac6c452b1606902bb69b/abstract-concepts/divided-jet-composition-carry-and-outer-read.md) gives a separate example of a next digit exposed by a coupled subtraction, not a map between the two constructions.
