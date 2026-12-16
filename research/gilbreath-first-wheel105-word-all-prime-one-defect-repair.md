# One larger difference repairs the first wheel-105 word at every prime

[The first new wheel-105 exclusion](https://github.com/eliottcassidy2000/abstract-structures/blob/46d3c6e627d0872f3715f8b099adef941d44b54b/concepts/guarded-computation/gilbreath-dyadic-lift-all-widths-and-wheel105-first-exclusion.md) concerns the word 1121212112122112122 in the branch of exact unit half-gap differences. Using the [minimum-cap and wheel-15 repair model](https://github.com/eliottcassidy2000/math/blob/213f249c02d430b42103782113374e48952c6103/research/gilbreath-minimal-gap-cap-and-first-square-precision-witt-pentagons.md), allow each absolute half-gap difference to have a fixed common residue c mod 3, for c=1 or 2. Call a difference above c a defect. Require the full translated offset set to be prime-admissible (omit at least one class modulo every prime), with the prescribed mod-three word.

* **c=1:** the exact minimum half-gap cap is **8**, at which three defects are needed. Cap **9** is the exact minimum with a single defect.
* **c=2:** the exact minimum cap is **13**, and one defect suffices at that cap. The cheaper wheel-105 cap alone is 10; adding the prime 11 already raises it to 13.

The witnesses, as half-gap sequences, are
```
c=1, cap 8: 6,5,4,8,7,8,7,3,2,1,2,3,4,3,2,1,5,6
c=1, cap 9: 9,8,7,8,7,8,7,6,5,4,5,6,7,6,5,4,8,9
c=2, cap 13: 3,5,7,5,7,5,7,9,11,13,11,9,7,9,11,13,5,3
```
For primes (2,3,5,7,11,13,17,19), their cumulative double-gap offsets occupy respectively (1,2,4,6,9,10,13,15), (1,2,4,6,8,8,13,14), and (1,2,4,6,8,11,12,13) residue classes. No larger prime can be exhausted by a word of length 19. Initial residues 172, 1153 and 403 modulo 1155 respectively witness the prescribed word and the first four odd-place checks; the other primes can choose compatible phases by CRT. For c=2, a defect-free lift would scale by the unit inverse of 2 modulo 105 and give a defect-free c=1 lift of the letter-swapped word, also known to fail.

Exact lower-bound replay: with wheel W and cap B, initialize state (u,0) with cost zero for each unit u≡1 mod 3. At letter x try each g from 1 to B, retaining (u+2g mod W,g) if it is a unit with residue x mod 3 and the old gap is zero (the sentinel) or its difference in absolute value from g is c mod 3. Add one to the cost if the old gap is nonzero and the absolute difference exceeds c. At equal states keep the smallest cost. The final minima are: W=105, c=1, B=7 impossible, B=8 costs 3, B=9 costs 1; W=105,c=2, B=9 impossible, B=10 feasible. With W=1155,c=2, B=12 impossible, B=13 costs 1. State compression loses no arithmetic data for this bounded-gap model: it stores the current prime residue at the same wheel phase and the actual previous gap.

The distinction is stronger than a wheel-105 repair: even the full local admissibility condition allows these fixed low-cap witnesses. They are patterns of offsets, not unconditional consecutive-prime examples. The [alternating-band conditional lift](https://github.com/eliottcassidy2000/math/blob/06424be0aab4801769995ef654e8559882c96749/research/gilbreath-alternating-unit-band-sharp-primorial-and-dickson.md) explains how an extra conjectural prime-tuple input can yield consecutivity for a fixed admissible pattern; it does not give an unconditional uniform run estimate.
