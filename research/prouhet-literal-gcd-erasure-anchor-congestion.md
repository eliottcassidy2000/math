# Literal radix-gcd recovery under erasures needs exactly f+1 anchor copies

The [all-order robust switch library](https://github.com/eliottcassidy2000/abstract-structures/blob/5062a06fdb57d6eaabad53f9b03183dc862254ba/abstract-concepts/prouhet-all-order-asymptotically-optimal-two-switch-library.md) distinguishes algebraic normalization from physical placement. There is a sharp combinatorial obstruction at the radix prime itself.

Take k≥2 and f≥0. A physically placed switch is a polynomial with coefficients in {−1,0,1} and nonnegative degrees, divisible by (z−1)^k. After erasing any f switches, require the gcd of the **literal** remaining values at each b≥2 to be exactly (b−1)^k, without stripping off known translation factors. Define occupancy of a slot as the number of switch supports using that slot. Then:

* At least **f+1 switches must use physical slot zero**. In particular literal recovery with globally disjoint writable supports is impossible for even one adversarial erasure, regardless of span or number of extra marks.
* The least possible maximum occupancy is **exactly f+1**, achieved at the same mark budgets as the all-order construction. It is not necessary to anchor the sparse switch when f≥1.
* If individual radix-power translation factors are stripped before the gcd is taken, occupancy one becomes possible, with unchanged mark count. This is a different observable.

## Proof and attaining placement

If at most f switches have a nonzero constant term, erase them all. Every remaining value at b=2 is then even, whereas the desired gcd is odd. This proves the occupancy and impossibility lower bounds.

For f≥1 use the unshifted products from the cited construction: one sparse switch P with step factors from a fixed prime family, and f+1 companion switches, each using steps from its own disjoint prime family. Shared step 1 poses no restriction. At every prime not dividing b, the quotient by (b−1)^k of any two of these switches has gcd one at that prime: multiplicative orders rule out common extra factors away from b−1, and at a prime of b−1 at least one of the two step families consists of units.

Place all f+1 companions at slot zero. Place P beyond all their supports by multiplying it by z^M. This translation does not affect their pairwise gcd at primes not dividing b. After at most f erasures at least two switches remain, including at least one unshifted companion. Its constant term is a unit, so the gcd at any prime dividing b is one. This meets the literal requirement. The sparse support is disjoint from all companions, so no slot has occupancy above f+1, and slot zero attains it. For f=0, place one of the two switches at zero and the second beyond it, which likewise attains occupancy one.

For example at order seven and one erasure the exact minimum **528 marks** is compatible with maximum occupancy **two**, but not with maximum occupancy one. The two constraints come from different arithmetic: the large parity supports price the mark count, and the radix prime prices mandatory overlap. If independent physical edits are required instead, translate all supports disjointly and explicitly remove the known radix powers from the read values before taking the gcd. There is no prime-distribution claim.
