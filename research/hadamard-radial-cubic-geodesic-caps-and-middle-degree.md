# Cubic radial geodesics: exact first-stage caps and middle degrees

For pinned F32 radial repairs with Frobenius and degree at most three on the final binary quotient, the [cubic optimum is 560 edits](https://github.com/eliottcassidy2000/math/blob/f7bdd232b213d0c095b44dd4b5f5e93ff9cbe160/research/hadamard-radial-cubic-repair-exact-walsh.md). At that exact geodesic total, a named direction needs first-stage cap **470**. A direction disclosed later needs **510**, with or without the option to choose the endpoint after disclosure. The census gives one cubic optimal endpoint for each of 12 palettes, so adapting the endpoint cannot help here.

## Exact census

The Walsh criterion for 560 edits is score 164 on the 51 nonorigin square orbits. The 120 palettes of unrestricted cost 510 can be skipped because their exact cubic optimum is at least 570. In the remaining 360 palettes, sort two character tables into score buckets. Retain each bucket pair with u+v+max(W3)>=164, then evaluate the linked third mask for every pair in that block. This enumerates ties too: 8301 pairs are inspected and exactly 12 give equality.

Each retained endpoint gives a first charge for each direction. On a corrected square let f be the number of unequal pairs on that direction's matching, and J(a) the number of those unequal pairs not containing the terminal label a. The minimum geodesic first charge is f+J(a); retain an already equal pair, and send each unequal pair to a. Multiply by five on each nonorigin Frobenius orbit. The pin contributes zero. The triples (direction-2 charge, adaptive worst, fixed-endpoint worst) occur as follows:
- (470,510,510): 2 palettes.
- (480,520,520): 2 palettes.
- (490,520,520): 2 palettes.
- (500,510,510): 2 palettes.
- (510,510,510): 2 palettes.
- (520,520,520): 2 palettes.

A sharp direction-2 example is palette `032111`, correction `0022030121012213110201131130032213010201023210311002`, charge vector (500,470,510). There are two attaining endpoints. Six palettes attain the 510 late-disclosure cap, each with one endpoint.

## Optional early moves on the two sharp direction-2 endpoints

For either endpoint attaining 470, the forced minimal middle has degree nine on the nine-bit, one-translation quotient. Each endpoint has nine optional equal-pair orbits with an equal label different from the target. Advancing any one costs 10 additional first-stage edits and saves the same 10 at stage two, hence preserves total 560. These are all geodesic middle choices for those two endpoints.

For those two endpoints, the minimum first cap is 480 for middle degree at most eight, 500 for degree at most seven, and 560 for degree at most six (the degree-three endpoint itself). This last middle-degree frontier is restricted to the two 470-cap endpoints, not all 12. Replay: index a one-translation quotient point by 16*x+floor(y/2), form the forced middle correction, then XOR single-orbit change vectors for each subset of the nine optional moves. A subset Möbius transform gives degree; the two full 512-state censuses agree. Combined table (first cap:exact degree -> count):
- 470:9: 2
- 480:8: 6
- 480:9: 12
- 490:8: 16
- 490:9: 56
- 500:7: 6
- 500:8: 38
- 500:9: 124
- 510:7: 24
- 510:8: 40
- 510:9: 188
- 520:7: 14
- 520:8: 42
- 520:9: 196
- 530:7: 8
- 530:8: 40
- 530:9: 120
- 540:7: 10
- 540:8: 10
- 540:9: 52
- 550:9: 18
- 560:3: 2

Uses the charge and optional-move descriptions of the [quartic geodesic calculation](https://github.com/eliottcassidy2000/math/blob/d3fa12dd939ecf5df35aed3ba4f8c0755c6b19d0/research/project11-radial-quartic-geodesic-caps-and-middle-degree.md) and [intermediate-degree moment budget](https://github.com/eliottcassidy2000/abstract-structures/blob/7d78094d7499bd8c0b7557518071251fb4d64d90/abstract-concepts/witt-staged-degree-repair-moment-budget.md). This is a finite point-model result.
