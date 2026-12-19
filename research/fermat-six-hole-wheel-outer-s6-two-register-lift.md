# Six omitted sites, two old sites, and the outer S6 lift

19 December 2026. This is a finite-exact wheel replay plus a separate equivariant counting theorem.

## The actual zero payment

The [wheel fronts calculation](https://github.com/eliottcassidy2000/math/blob/232ea7813ece4c25ebaccac1d43f5c95b3f855eb/05-knowledge/results/nim39_fraction_dynamics_20261210/GILBREATH-WHEEL-FRONTS.md) uses anchor A=18,540,479. Trial division through the closed interval [A−16,A+24] gives exactly these consecutive-prime offsets:

    -16,0,2,12,14,18,20,24.

The omitted odd nonmultiples of 3, with their least prime divisors, are

| Offset | −12 | −10 | −6 | −4 | 6 | 8 |
|---|---:|---:|---:|---:|---:|---:|
| Least divisor | 11 | 101 | 7 | 5 | 5 | 7 |

The old pair of holes is {6,8}. The extended half-gap row is (8,1,5,1,2,1,2). Its repeated absolute differences are (7,4,4,1,1,1), (3,0,3,0,0), (3,3,3,0), (0,0,3), (0,3), (3). Thus **3 is the winning height, not a count of surviving wheel positions.** The sibling is zero and the winner still reads 3. The four new omissions are not themselves a cost.

## An equivariant comparison, not a symmetry of the primes

On the six holes define a duad D={6,8} and a perfect matching N={{−4,6},{−6,8},{−12,−10}}. The first two matching edges pair equal least-divisor labels (5 and 7); the last simply pairs the two leftover sites. D is **not** an edge of N. Identify D with its ordinary transposition t, and N with the product m of its three swaps. Then D is an edge of N iff t and m commute: conjugation by m sends the support D to its image under the matching involution.

The classical [outer involution on conjugacy classes](https://math.stanford.edu/~vakil/files/sixjan2308.pdf) interchanges ordinary and triple transpositions. The duad-only 15-point action and the matching-only 15-point action are not isomorphic as S6-sets: a single transposition fixes 7 duads (one own support, six disjoint) but 3 perfect matchings (the remaining four points can be paired in three ways). Their equivariant comparison lives on pairs (t,m); an outer automorphism α acts by the twisted bijection (t,m) → (α(m),α(t)). It preserves the commutation bit.

There are exactly two S6 orbits: 15·3=45 commuting pairs and 15·12=180 noncommuting pairs. After fixing a duad, its stabilizer is transitive on the 3 containing matchings and on the other 12, since in the latter each old point has a different partner in the remaining four. The real wheel instance belongs to the 180-state orbit. Each projection from that orbit onto a single register has fibers of size 12. It is the smallest transitive S6-set with equivariant projections that realize this actual comparison pair: the joint map of any such set must surject onto its orbit. This is a statement in the relabeling model, not a claim that the actual prime block has 180 arithmetically possible states or that all relabelings preserve its order.

## What it has to do with towers

S2 has trivial automorphism group, so its first step is collapse. For S6 the inner embedding is injective and has index two in Aut(S6); the outer operation exchanges two faithful descriptions, rather than throwing away coordinates. The other symmetric-group sizes satisfy the standard self-isomorphism statement (include the trivial cases; for nontrivial n≠2,6 this is completeness). The wheel's zero payment is a failed statistic, not a group automorphism or a model of tower periodicity. The precise common language is a **projection that hides a register**, versus a **bijection after retaining both registers**.

Archive routes: [named partner versus two shores](https://github.com/eliottcassidy2000/math/blob/232ea7813ece4c25ebaccac1d43f5c95b3f855eb/research/fus-two-shore-matching-nine-clock-joint-law.md), [two-arc Hamilton selector](https://github.com/eliottcassidy2000/math/blob/232ea7813ece4c25ebaccac1d43f5c95b3f855eb/research/two-arc-hamilton-selector-and-signed-nine-clock.md), and the [radical-quotient obstruction in finite tower loops](https://github.com/eliottcassidy2000/math/blob/232ea7813ece4c25ebaccac1d43f5c95b3f855eb/research/fermat-collatz-automorphism-tower-periodic-mark-obstruction.md).
