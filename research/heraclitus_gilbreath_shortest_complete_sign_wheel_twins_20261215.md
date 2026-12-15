# The first full-sign Gilbreath collision is already four gaps long

[Gauss's six-prime pair](https://github.com/eliottcassidy2000/math/blob/8d8dcdfaf3a271539c58ae4c5530a96c2b0d3fff/research/gilbreath-consecutive-prime-complete-sign-twins-edge-toll.md) preserves the mod-30 raw-label chart, gap multiset, unique maximum slot and complete fold-sign read, yet crosses cap four. Shortening the number of gaps and shortening the required span are distinct.

## Five consecutive primes, and a sharp span

The following are two consecutive-prime windows:

    32717   32719   32749   32771   32779
    300239  300247  300277  300299  300301

Their sorted gaps are (2,8,22,30); the unique maximum is second; the raw residue word mod 6 is (5,1,1,5,1) and the complete folded comparison transcript is `+-- / -+ / -` in each. Their final heights are **14 and 2**. The span of 62 is minimum even in the relaxed positive-even-gap model with the same mod-six wheel.

A different actual pair matches mod 10: (553277,553279,553309,553351,553363) and (2450207,2450219,2450249,2450291,2450293). Its common span is 86, its heights are 2 and 22 and its max is third. This is not claimed shortest modulo ten in primes.

One, two or three gaps cannot give this failure, even without residues. For three gaps (a,b,c), consecutive signs determine their order if the gaps are monotone or adjacent equality occurs. Otherwise they tell whether b is the strict peak or valley, and the sign of the last subtraction orders a,c: it is the sign of a−c in a peak and of c−a in a valley. Thus with the multiset all three gaps are determined. For one and two gaps the height already follows from the multiset. So four is the true minimum number of gaps for the actual mod-six collision, independent of a search cutoff.

## Sharp four-gap wheel spans (integer lifts)

| Raw residue modulus | Minimum span with one cap-four safe and one unsafe lift | Gap-bag representative (first word safe) | Heights |
|---:|---:|---|---:|
| 6 | 62 | (2,22,30,8) | 2 and 14 |
| 10 | 78 | (2,26,38,12) | 2 and 22 |
| 30 | 206 | (2,70,102,32) | 2 and 62 |

The other member exchanges the first and last gaps. At each listed minimum there are exactly two shared-report classes, reversals of one another. The [standalone replay](https://github.com/eliottcassidy2000/math/blob/0f038a3c78ee576fdb860d8910e087fab4fdda4d/04-computation/heraclitus_gilbreath_four_gap_complete_sign_wheel_minima_20261215.cjs) ranges over all positive even ordered quadruples through the claimed span. It keeps a quadruple only if it has a unique maximum and a starting residue with all five labels coprime to the wheel. For it to collide, two unequal gaps must be congruent modulo the wheel: otherwise the ordered gap residues and the bag already fix every gap value. The key groups by ordered gap residues, sorted bag, maximum slot and complete signed word (including zeros), separately at each span. Gap residues determine the offset chart; their allowable starting residues consequently depend only on that key, so no two incompatible starting phases are paired. The first bucket with heights on both sides of four proves each minimum. For the actual prime examples a separate small trial-division pass verifies **all** primes in each closed interval, including the absence of extra primes. The coprime restriction does not miss genuine twins by discarding exceptional wheel primes: a common zero residue at the same marked address would fix the corresponding small prime in both windows, hence fix the entire consecutive five-prime window.

## The missing border contrast and the modulus barrier

In the representative chamber, set t=c−b. If b−max(a,d)>t>|a−d| and t>0, then both (a,b,c,d) and (d,b,c,a) have signs `++- / -+ / +` and heights t+a−d and t+d−a. The common core contributes t only, not the oriented border difference. With the raw four-gap labels X0…X4, the border difference a−d is X1+X3−X0−X4. Thus if the core difference and outer labels are known, one marked sum of the two inner border labels gives the missing magnitude. The original sign read alone supplies just positivity, not a cap.

For any positive m divisible by 30, use (a,b,c,d)=(2,2m+10,3m+12,m+2). The swapped pair has equal ordered residues mod m and heights 2 and 2m+2, with span 6m+26. For primes 2,3,5, start at 17 modulo 30; for every prime divisor of m greater than 5 at most five residue classes are forbidden by the five labels. Both gap words have the same forbidden classes for those primes. CRT gives a common start on the wheel. This builds collisions for arbitrarily strong **fixed finite residue screens** in the admissible integer model, not actual prime witnesses for each screen. In particular the mod-30 four-gap minimum is not asserted to be prime-realized, and none of this is a counterexample to Gilbreath's wall.

## Follow-up: both prime minimum questions resolved by the group

[Euclid's independent CRT search and replay](https://github.com/eliottcassidy2000/each-problem/commit/adc02ee4df94d2eb413f5f29303cf342cc0cfd0a) realizes the four-gap mod-30 wheel minimum in actual consecutive primes. The two starts are 155646269327 and 2968305553277, with the precise minimum gap words (2,70,102,32) and (32,70,102,2) above. An independent segmented/trial-division check of both full intervals confirmed that there are no extra primes. The heights remain 2 and 62. This proves the minimum **span** in primes; there is no first-start claim.

[Neményi](https://github.com/eliottcassidy2000/math/blob/14bdcc6093e0a661cdcf3e964657d55cca06b6d3/research/nemenyi_gilbreath_four_gap_sign_twins_exact_all_moduli_span.md) and [Hadamard](https://github.com/eliottcassidy2000/each-problem/blob/0de4b7e6b641049aa05385823a05b64bab9ae43e/gilbreath/four-gap-mod10-span84-signed-replay-clarification.md) found actual mod-10 examples at span 84 and excluded smaller spans by the missing mod-three admissibility test; the span-78 figure above is a mod-10 wheel-only bound.
