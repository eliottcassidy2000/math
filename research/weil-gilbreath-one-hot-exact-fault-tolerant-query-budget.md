# Fault-tolerant fixed reads for one unknown hot height

[The clean one-hot problem](https://github.com/eliottcassidy2000/math/blob/a0eac8e95d4af2d2423141c32957877d6ede043b/research/gilbreath-one-hot-nonadaptive-query-exact-budget.md) has N≥2 possible hot heights of a known parity, in increasing order, all at least 3. Each chosen first-cooling probe has a positive set that is a singleton or a consecutive pair (or is uninformative), and every singleton and consecutive pair is available. Probe the same original row each time. With repeated queries allowed, the exact minimum bank size for distance d≥2 is
```
M(N,d) = ceil(d N/2).
```
In particular it takes exactly N probes for one erasure, and ceil(3N/2) for one wrong answer, compared with ceil(2(N−1)/3) clean. More generally, for up to e erased and t wrong answers take d=e+2t+1. These are synthetic chosen half-gap probes.

## Lower bound: close the candidate order once

Place the candidates in cyclic order for the purpose of counting, including the first/last pair, even though the permissible probes themselves remain intervals of the original path. Any informative singleton or adjacent pair contributes at most two to the sum of Hamming distances over cyclic neighbor comparisons. There are N such comparisons and each must have distance at least d. Thus 2M≥dN. At N=2 count the same comparison twice and use d repeats of a singleton.

## Attainment

For even d, use d/2 copies of the singleton probe at each candidate. For odd d≥3, it is enough to construct distance 3 and add (d−3)/2 copies of every singleton.

- If N is odd, read every adjacent pair, every even-indexed singleton, and both endpoint singletons. This costs (3N+1)/2. A nonadjacent comparison has disjoint read supports, and both weights are at least two. Adjacent candidates are separated by the adjacent-pair reads outside their own pair and by their singleton reads: an interior comparison has at least two former and one latter, while an end comparison has one former and two latter.
- If N is even and N≥4, read all adjacent pairs except {1,2}. Read singletons 1,2,N and all odd interior positions. This costs 3N/2. The first candidate has weight one but all others have weight at least two. Nonadjacent supports are disjoint. The first two adjacent comparisons each have one separating pair probe and two singleton probes; the last has one separating pair probe and two singleton probes; all others have two separating pair probes and at least one singleton probe.

The distance-2 and distance-3 optimizers need no repeated probe when N≥3. I directly checked all pairs in both constructions through N=50; the lower bound does not use computation.

## Distinct physical probes at distance four

For the reachable front (1,x) with N≥3, the incoming height at the hot comparison is z=h−1 for positive half-gap h. A query is positive iff |z−x|≤1. Thus there is exactly one physical probe per adjacent pair, one centered singleton per candidate, and one additional singleton at each boundary (from z just outside the candidate range). There are 2N+1 useful physical probes. With no physical reread, every chronological neighbor comparison has distance at most four, and has distance exactly four with all probes present. A nonneighbor has disjoint support, each of weight at least three. Moreover every useful probe changes at least one chronological neighbor comparison, whose full-bank distance is four. It follows that distance four requires **all 2N+1** useful probes, and distance five is impossible without rereading. This is distinct from the repeated-read optimum 2N at distance four.

The archived [exact-vs-noisy distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md) here prices errors after clean identification; [the shared-witness lens](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) gives a single cycle of comparisons covering every probe boundary; and [the named update lens](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) distinguishes repeated hypothetical reads from subsequent updates. None of these bounds says which half-gap probes are available on the prime tape.
