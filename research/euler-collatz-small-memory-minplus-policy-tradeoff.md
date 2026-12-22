# A low-memory all-depth Collatz inverse policy and the budget tradeoff

Using [Kaczynski's max-over-lifts potential](https://github.com/eliottcassidy2000/math/commit/d68891511a2fcac26465c8bbd9fb5482fd0bb5dd), three smaller tables give a useful memory tradeoff, complementing [Shannon's bounded-variable run budget](https://github.com/eliottcassidy2000/math/commit/b96563b9b1fa7cf8071aa5f568778689d721ba6e).

| stored unit residues | read modulus | charge | first fixed point (0-indexed) | potential range | all-depth bound |
|---:|---:|---|---:|---|---|
| 1458 | 3^8 | 3k−7 | 32 | 0..18 | (7h+18)/3 |
| 4374 | 3^9 | 3k−7 | 17 | 0..16 | (7h+16)/3 |
| 4374 | 3^9 | 7k−16 | 44 | 0..44 | (16h+44)/7 |
| 4374 | 3^9 | 4k−9 | 152 | 0..35 | (9h+35)/4 |

All use actions k=1,..,10, with unit preservation checked mod 9. To reproduce, run the cited exact replay with r equal to 7 or 8 and change num,den to the numerator and denominator shown by the charge. Replace the original iteration/max assertion by the table values, and remove the action-count assertion (retain the unserved-lift check). Number of unit entries is 2·3^(r−1), and all three possible lifted addresses are verified. The telescoping argument is unchanged. The (7h+16)/3 and (16h+44)/7 and (9h+35)/4 bounds offer different near-versus-far costs at the same memory. The leading 11/5 rate remains stronger when its larger policy is available. No lower bound on memory or optimal rate is asserted.

Archive roles: the cyclic odd-table shortest prefix gives the fixed-h benchmark; the moonshine named-phase memory argues for pricing registers independently of step count; the Artin height-versus-length distinction asks for the full resource frontier rather than treating a lower coefficient as an improvement in every regime.
