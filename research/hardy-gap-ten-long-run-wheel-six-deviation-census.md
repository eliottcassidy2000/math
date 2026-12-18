# Gap-ten prime runs: the last wheel survivors are rich in deviations from six

The earlier [two-height anchor wheel](https://github.com/eliottcassidy2000/math/blob/7adcbaccd491356a5a0b6878f7821e8e2b3f223a/research/hardy-gilbreath-gap-anchor-bounded-deviations-prime-wheel.md) controls one exceptional gap size. Keeping all five possible even gaps up to ten gives a finite exact census near the end of the gap-ten run. Among **all locally admissible gap words** of lengths 73, 74, 75 and 76, the respective counts are **154, 6, 0 and 0**. Every length-74 word has at least **54 gaps different from six**, and 54 is attained in the wheel. This independently certifies the 74-gap ceiling for actual consecutive primes. It does not certify the six surviving words as consecutive-prime runs.

## Replay specification

A word is admissible iff, for every prime p, its start and prefix sums omit at least one residue mod p. Only p≤n+1 matter for an n-gap word. Gap sizes are in {2,4,6,8,10}; the 2-wheel is automatic. Work first mod W=3·5·7·11·13·17·19=4,849,845. Its unit directed graph has an edge v→v+g for each allowed gap g if the new vertex is a unit. It has 1,658,880 vertices, 2,398,275 edges, and longest path 83. We used the following finite backward recurrence (the equality test also checks acyclicity, though that is not needed to certify lengths ≤76):
```
Alive[0] = units(W)
Alive[j+1] = {v in Alive[j]: some g has v+g mod W in Alive[j]}
```
To lift length n, take all pairs (v,r) in Alive[n] × units(23·29). At layer i keep directed transitions by g that land in Alive[n−i] and a unit modulo 23·29. Prune back from the final layer so every retained transition belongs to a full-length path. Enumerate all resulting gap words, deduplicate, and test prefix sums mod 31,37,41,43,47,53,59,61,67,71,73. Every smaller odd prime has already been checked by the graph. At the largest length tested, all primes above 73 have more than n+1 residues.

| gaps n | start pairs surviving W·23·29 | labeled full paths | distinct words before remaining wheels | all-prime admissible | minimum non-six gaps |
|---:|---:|---:|---:|---:|---:|
| 73 | 12 | 6780 | 6780 | 154 | 50 |
| 74 | 6 | 792 | 792 | 6 | 54 |
| 75 | 4 | 58 | 58 | 0 | — |
| 76 | 2 | 2 | 2 | 0 | — |

For a length-74 witness achieving 54 deviations, the gaps divided by two are the following digits:
```
12313212151545435343354212345424332345315151212433534353421543245432123423
```
This word has 20 six-gaps, not 20 six-gap *blocks*. Its existence is an exact local-wheel check only.

## Consecutive-prime consequence

Starting above 73, a 75-gap actual run would have to appear among the all-prime admissible length-75 words, because none of its primes can equal a wheel prime. For starts at or below 73 the gap 113→127 already breaks any such run: at most 28 even gaps lie between 3 and 113, and 2→3 is odd. Therefore the upper bound of 74 gaps (75 primes) is unconditional. A separate sieve through ten million found no run above 11 longer than 24 gaps; nonoccurrence in that finite range is not a global exclusion of the survivors.

This counts local candidate words, not windows in a prime asymptotic. It complements the [depth-six full-phase wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/55d4952f42f691abfbfbde1232e98ae43b2bf05d/abstract-concepts/gilbreath-depth-six-gap100-full-phase-wheel-cap.md): there the allowed arrows are additionally restricted by a Pascal phase. Here no phase is imposed; the marked statistic is how often the gap size six must be abandoned. Neither argument controls a first failure at the Gilbreath leading wall.
