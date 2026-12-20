# One well-placed test fixes the doubled wheel's unread endpoint

[Parmenides's endpoint audit](https://github.com/eliottcassidy2000/abstract-structures/blob/aad1534322c09c3d5fecacad59b05d30aea4741f/abstract-concepts/gilbreath-doubled-binary-seed-three-terminal-positions.md) leaves three final positions on the 524,288-gap prefix with the original nine-test wheel (starting prime 3, standard bands and parity, no endpoints read). The different endpoints are irrelevant to the common binary row 134. If the endpoint itself is desired, **one extra divisor test suffices, and 7 is the unique one-test extension**. It kills one endpoint directly and the other by cutting an interior branch.

The [six optimal panels for the original row-110 seed](https://github.com/eliottcassidy2000/math/blob/b1b63b21417198d378ecce545a4bc8bf000371c4/research/shannon-gilbreath-row110-complete-optimal-panel-families.md) leave these final positions on the doubled prefix:

| Panel | Reachable final positions |
|---|---|
|Either nine-test panel (761 or 1237)|7,754,113; 7,754,117; 7,754,129|
|Ten-test panel with appended {7,17}|7,754,113 only|
|Ten-test panel with any of the other three pairs|7,754,113; 7,754,117|

The three other pairs are {17,43}, {43,101}, {43,1171}, appended to {3,5,13,47,67,71,761,1223}. This table classifies endpoint ambiguity, not whether all six also certify the doubled binary seed.

## One-test uniqueness for the original nine-test panel

The last singleton location under the original panel is 7,753,903 after 524,277 gaps. The final 11 bands have lower endpoints

    3,11,4,15,15,3,1,3,28,2,16.

From that singleton, the numbers of suffix paths to the three endpoints are 8, 8, and 2. The first two endpoints share an actual prime-compatible path up to 7,754,081, and then 7,754,117 itself is the only changed position on one such path. Its factors are {7,197,5623}; a single test must be among these. Neither 197 nor 5623 rejects the following allowed suffix to 7,754,129:

    7753913,7753939,7753951,7753981,7754011,7754021,
    7754023,7754029,7754089,7754093,7754129.

For 7 both paths to that last endpoint are rejected, while 7 also rejects 7,754,117 directly. A test applied only at the last position would need two different tests: 7,754,129 factors as 1553·4993, disjoint from the other endpoint's factors. Thus retaining intermediate position constraints saves a test.

## Exact replay rule

Generate the raw bands from the first 524,288 consecutive-odd-prime gaps, then give the verifier only their lower/upper values. Start the state set at {3}; opening each new layer means adding twice each allowed half-gap to each live position and rejecting proper multiples of the selected test primes. No endpoint filter is applied. The final set gives the table. For the last singleton and suffix counts, retain the last layer of size one and enumerate the remaining eleven choices from there. All six wheel frontiers have at most five simultaneous positions, so the forward calculation needs only a few integers per layer.

This is endpoint recovery for one fixed finite prefix, not a statement that its alternate compatible paths are themselves prime tapes.
