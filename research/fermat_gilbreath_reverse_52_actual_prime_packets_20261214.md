# Actual consecutive primes realize the reversed (5,2) trap on both edges

[Inverse-row and segmented sieve replay](https://github.com/eliottcassidy2000/math/blob/ebfab8c9f9426a7a307c8d91bbac46eada1b90bf/research/fermat_gilbreath_reverse_52_prime_overlap_20261214.js).

[Lagrange's forward-phase theorem](https://github.com/eliottcassidy2000/math/commit/81531eaf0f1fe79de17977803a2c226fd074fc21) rules out (2,5,2,5) on even one edge of consecutive primes above 5, and gives wheel-admissible but not actual examples for the reverse phase. The reverse phase **does occur on both edges**. Overlapping the two inverse windows is essential for the shortest four-reading example; a join at only one shared half-gap searches width 7 and misses the actual width 6.

## An exact width-six common word that does not reset both rails

The following seven primes are consecutive:
```
7378219, 7378229, 7378243, 7378271, 7378291, 7378297, 7378307.
```
Independent trial division verifies all these primes and every intervening odd integer. Their half-gaps and difference rows are
```
5 7 14 10 3 5
2 7 4 7 2
5 3 3 5
2 0 2
2 2
0
```
Thus the **whole** common edge word is (5,2,5,2,2,0), although the raw row is not palindromic. As shared drivers it sends the even pair {0,2} back to {0,2}, while it merges the odd pair {1,3} to 1. Equal edges do not by themselves imply reset, even in a literal consecutive-prime packet.

For a prescribed edge word w of length r, start from its last entry as a row of length one. When a known lower row is v and the parent starts with w_i, every parent has x_0=w_i and x_(j+1)=x_j±v_j≥0. Retain positive entries on the raw row. This enumerates all left prefixes; right prefixes are the reversals. At a candidate total width n between r and 2r−1, require the left-row suffix and right-row prefix to match in all 2r−n positions. This proves exact local minima, not just an upper bound from one way of joining the rows:

| Reverse readings r | Least raw integer width | Least wheel-admissible width | Number of admissible rows at that width |
|---:|---:|---:|---:|
| 3 | 5 | 5 | 2 |
| 4 | 6 | 6 | 2 |
| 5 | 7 | 8 | 2 |
| 6 | 8 | 8 | 2 |
| 7 | 9 | 10 | 2 |

For r=4 there are no inverse overlaps at widths four or five, and exactly four rows at width six: (5,7,14,14,7,5), (5,3,10,10,3,5), and (5,7,14,10,3,5) with its reverse. The palindromes fail mod 3; the other two pass every wheel prime. The witness above therefore attains the true minimum width, not just a cutoff from prime search.

## Six shared readings on actual primes, without a short-width claim

Use a left endpoint packet beginning at 269541043, with half-gaps (5,3,10,6,20,6), and a right endpoint packet from 292349179 through 292349279, with half-gaps (6,20,6,10,3,5). Reversing the second list gives the first exactly. Its left reads are (5,2,5,2,5,2), so the block of all consecutive primes from 269541043 to 292349279 has this word on **both** edges in its first six readings. Only the first and last six half-gaps control those readings; the interior is unrestricted. Both short endpoint packets were verified by trial division, including their intervening integers.

A segmented sieve gives π(269541043)=14687895 and π(292349279)=15860178, so this block has 1172283 half-gaps. This is also the shortest six-reading block in the census with all sites ≤300000000, not an absolute minimum: there are two admissible width-eight inverse rows, starting (5,3,10,24,24,14,7,5) and its reverse, whose actual occurrence is unproved. In the sieve there are six occurrences of the word on a left window and two on a right window, up to that cutoff. For each right occurrence compare with the latest already completed left occurrence; all other compatible left starts give larger width. This covers disjoint as well as overlapping windows.

Through 100000000, the shortest observed five-reading block had width 65536, a finite census value and not a dyadic theorem. A parity or CRT screen alone would not yield either the actual small four-reading example or the large six-reading lift. Neither block starts at prime 3. These are existence and finite exclusion results for local prime packets, not a theorem on the Gilbreath apex.
