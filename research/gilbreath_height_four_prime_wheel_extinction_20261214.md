# Origin 4 is extinguished by depth two throughout the prime triangle

Begin with the [ordered residue rise budget](https://github.com/eliottcassidy2000/abstract-structures/blob/d326a42a28101cfa687ecb8b177b8125ced825f2/cards/marked-ray-escape/gilbreath-boundary-residue-rise-budget.md) and [borrow lift](https://github.com/eliottcassidy2000/abstract-structures/blob/df5a6f181373d6513658383b4051caf2cd6fae19/abstract-concepts/rule90-borrow-and-tournament-edge-register.md). Heights are half-gaps between consecutive odd primes and their iterated absolute differences. A cell is orange if its height is at least 2. Each orange cell traces to a unique top origin by following the larger parent. Read forward: the height decreases by exactly the nonnegative sibling height at every step.

## The whole-triangle theorem

No orange cell at depth at least two can have origin height 4. The one-step bound is sharp on consecutive primes 89,97,101: half-gaps (4,2) produce height 2.

Proof. Adjacent half-gaps that are congruent and nonzero modulo 3 make their three primes cover all residues mod 3. Thus they are impossible in the odd-prime tape except if the triple starts at 3, and the actual triple there has both half-gaps 1. For an origin 4 to stay orange at the first step it must pay a sibling of 1 or 2, since top half-gaps are positive. Sibling 1 is impossible as 4 and 1 are both 1 mod 3. Thus the first pair is (4,2) or (2,4), leaving height 2. A second step must pay a zero height in row one. Its adjacent row-one cell overlaps the first pair in exactly one top gap, so a zero means an adjacent copy of that shared half-gap. Both (4,4) and (2,2) are excluded by mod 3. Any longer orange route would have to survive its first two steps. For height 2 the first positive sibling already kills the orange.

## The aligned all-even cone and a wall consequence

For any row and an even target at a later row, a route with only even siblings between that row and the target exists if and only if the entire base of that cone on the chosen row is even. In the forward direction, expand the support interval of the marked route one endpoint at a time. The origin is even; if all current base bits are zero, the parity of the next sibling is precisely the newly added endpoint bit (its Pascal coefficient is one). Thus all base bits are zero. The converse follows by propagation.

More generally, if a route to an even target has a last odd sibling at parent row r, then the whole base of the cone at row r+1 is even. The corresponding base at row r is entirely odd: all its adjacent parity differences vanish and it includes the odd sibling. At a fixed target this pins r to the last odd bit of the column through the target, independent of which route was chosen.

An origin 3 must pay a twin half-gap 1 at the first step and then skip only zeros. The base at row one would consequently be all even; the top base would have constant parity, here odd. A wall prefix of length at least three starts (1,1,2), so that fails. The two shorter wall values are 1 and 0. Together these observations exclude origins 2,3,4 from *every* orange on the actual wall, without a bound on depth. Origin 1 cannot produce orange by monotonicity of height on its route.

For origin 5 a first sibling 2 is excluded mod 3; a first sibling 3 leaves height 2 and would force top parity constant, impossible at the wall (shorter wall values as above). Hence any surviving height-5 origin at the wall starts by an adjacent twin gap. At the second step a zero toll would require an equal pair (5,5) or (1,1), by the same overlap argument as for height 4. The former is impossible mod 3; the latter is only the initial two half-gaps and neither has a neighboring 5. A second toll 2 leaves height 2, so no further odd toll is possible. There would be exactly one odd toll, at row zero; the aligned cone again forces the whole top parity to be odd, impossible. Thus any height-5 source of a wall orange must start with **tolls (1,1)**. Up to reversal the first three gaps in its support expansion are (4,5,1), (6,5,1), or (5,1,2): extending on the 5 side requires a neighboring 4 or 6; extending on the 1 side requires a neighboring 2.

The anchored cone starts at height 1 in row two, so the gcd of row two is 1. For any route, the gcd of a row is the gcd of its next row together with the skipped entry: reconstruct the row by signed sums of adjacent differences from that entry. Thus an orange apex requires a further positive toll after the two initial steps, by the [forced-gcd observation](https://github.com/eliottcassidy2000/math/blob/1fa790f1cf27346364f8b7eb8986648dcce4313d/research/gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md). The odd-target case is impossible. A height-5 route can only reach height 2, paying its third and final 1 at the last odd wall bit.

## Why the next tier is different

Actual interior longevity reaches depth 15 from height 5. The block of consecutive primes beginning 21529 and ending 21673 is
```
21529 21557 21559 21563 21569 21577 21587 21589 21599 21601 21611
21613 21617 21647 21649 21661 21673
```
Its half-gap word is (14,1,2,3,4,5,1,5,1,5,1,2,15,1,6,6). The depth-15 apex is 2, with top origin 21577 and nonzero sibling tolls 1 at steps 1,2,12 (steps numbered starting at 1). In the first 100,000 odd-prime half-gaps scanned through depth 128, the largest orange depths found for origin heights 3,4,5,6,7,8 were 13,1,15,16,20,19. The depth-15 example does not transfer to the prime-3 boundary. The mod-3 argument for 4 is a theorem on all depths, unlike these empirical lifetimes.
