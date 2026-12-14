# Through prime 37, the first mixed-template bridges open at 42

**FINITE-EXACT, with necessary bounds for actual primes.** Keep the ten specified depth-37 marks (four two-hot T and six five-hot F) from the [weighted through-23 scan](https://github.com/eliottcassidy2000/math/commit/8bfbcc3e671b76471be7a797f1a03b488e3b308f). The new wheel includes all odd primes through **37**. Connector caps below are in actual prime-value units; no global hot quota is imposed. Unlike the [repeat threshold at 66](https://github.com/eliottcassidy2000/math/commit/61b673de6157ccb3d4afe5e010edfa3478216474), the first bridge is a local phase test.

| Physical cap | Labeled directed phase edges | Available directions | Maximum marks |
|---:|---:|---|---:|
| 40 or less | 0 | none | 1 |
| 42 | 6 | F→T, T→F | 2 |
| 44 | 10 | F→T, T→F, F→F | 2 |

An edge is labeled by the two actual templates and one pair of endpoint placements modulo the wheel. At cap 42 each surviving bridge has three forced 42-unit gaps. At cap 44 each mixed bridge still needs at least three gaps of size at least 42. Both F→F bridges have 22 wheel holes of size 42 and five of size 44: any actual connector fitting cap 44 requires **27 gaps of size at least 42**. The shortest mixed seam is 4,639,196 in both directions; the F→F seam is 48,498,234. These are physical last-to-first distances. These facts apply if the marked words actually occur in consecutive primes above 37; attainment is finite-wheel only.

## Why the lift is complete

Use shared end/start phases as in the [two-prime bridge Atlas card](https://github.com/eliottcassidy2000/abstract-structures/commit/c8515efa47414fc53e6fa0a9722c8c12b40b41e9). Generate the through-31 wheel's cuts above half-cap 17 without scanning its full period. Starting from the through-23 units, the primes 29 and 31 delete only alternating labels in any run of multiple deleted units, since neither can delete two consecutive old units (old largest gap is 20). A run of five deletions would include three same-prime sites at consecutive steps of that prime: successive distances between those sites are positive multiples of that prime and at most 40. One of the three would be divisible by 3, impossible for an old wheel unit. Hence every new hole is captured by at most four consecutive deleted sites (the argument is an upper bound, not a claim four are attained). CRT tests the assignments and requires both enclosing sites to survive. The two new wheel gaps of half-size 29 guarantee that no bridge with half-cap at most 22 can add a full through-31 period.

The through-31 test supplies respectively 4, 12 and 24 labeled edges at half-caps 20, 21 and 22. For the 24-edge bank, lift both marked words with the **same** residue shift mod 37. The lift has 44 admissible labeled endpoint pairs before checking the connector. Scan only the corresponding earlier bridge arcs; remove a lift as soon as its next surviving unit exceeds half-cap 22. This leaves ten labeled edges, six at half-cap 21 and none at 20. No permitted edge's ending position is another permitted edge's starting position, even if labels are discarded, so no three-mark path exists. All the retained holes are disjoint open intervals. A gap of at most 44 cannot contain two holes of length at least 42, so the computed hole count transfers as a lower bound on actual long gaps. Taking every wheel unit between the named marked cones realizes each surviving bridge and its listed cost on the finite wheel.

[Standalone Node.js replay](https://github.com/eliottcassidy2000/math/blob/14687977249b4f72a06b57505560666ed7affa5c/04-computation/gilbreath_mixed_bridges_37_erdos_20261214.js). This does not control other defect shapes, an unbounded-gap strip, or the Gilbreath anchor.
