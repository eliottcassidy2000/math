# A free-turn age block has at most nine joint ranks

Combine the [shared ordinary-toll budget](https://github.com/eliottcassidy2000/math/blob/7b3e7157ffdf1088b818a2dfc3f1e16074795760/research/gilbreath-prime2-three-view-shared-toll-budget.md) with the [oriented free-cluster endpoints](https://github.com/eliottcassidy2000/math/blob/d784bc7a2fd4a0a6f7964d08508cb0affc874410/research/gilbreath-prime2-dyadic-straight-gaps-merge-turn-packet-endpoints.md). Use the same actual-prime collar anchor, published half-gap cap 738, and prospective first-failure assumptions. The bounds below are necessary conditions, not an exclusion on the primes.

**Result.** After age 33,554,431, the unmerged free endpoint register must occupy at least **1,557 distinct degree blocks of width 16,384**. This is a distribution condition alongside the existing endpoint count. Irrespective of earlier block population, the same anchor requires a free turn at age at least **110,034,945**.

## One block cannot cross two origin boundaries

Set Q=2P=16384, and sort original, unmerged endpoint atoms by their degree D. The atom is A_D(i+c). For an endpoint of end type at turn age t=D+1, c=−L_t+(+1 if the outgoing step is left, otherwise −1). For start type at turn age m=D+2, c=−L_m+(−1 if the outgoing step is left, otherwise 0). Absorb any fixed offset in the physical low origin into c. Then c=b_D+e, where b_D=−L_(D+1) plus that constant and |e|≤1; b_D only rises by 0 or 1 per degree.

In a block of Q consecutive degrees the spread of c is at most Q+1. For its quotients floor(c/Q) to span three bands, the spread would have to be exactly Q+1. Equality forces the two extreme degrees to be the first and last in the block, e=−1 at the first and e=+1 at the last, with *every* intervening growth step left. But at that first degree an end endpoint must have outgoing left (e=+1); a start endpoint uses the next left growth step and has e≥0. Thus the required e=−1 is impossible, and at most two adjacent origin quotients occur.

Apply the common high cut K and all three banks, with the standard low filter and cropping. In a fixed degree block the high parameter d=floor(D/Q)−K is constant. For two consecutive origin quotients s,s+1, every high vector in any bank lies in the common span of the three vectors
```
binom(s,d−t),  binom(s,d−1−t),  binom(s,d−2−t).
```
This is Pascal's rule, since both views of either quotient use only its borrow and no-borrow high vectors. Thus each bank has rank ≤3 from that block, and all three have rank sum ≤9. Here we keep the original endpoints, before dyadic or nondyadic merges. Their sum is the same exact filtered matrix, so the new block bound and the earlier merged-count bound can both be required. The three-origin impossibility uses the actual endpoint sign correction, not merely a generic monotone interpolation.

## Tail profile through every available high cut

For any 0≤K<P−1, the same physical banks have aggregate rank at least 3(P−K)−2 after K high differences. Degrees below QK are annihilated. The two cropped columns each and the shared ordinary tariff for L≤735 debit at most 6+4418. Thus the surviving unmerged free register has rank sum at least
```
R(K) = 3(8192−K)−4426.
```
When this is positive, if b(K) is the number of occupied original degree blocks at or beyond K, the new constraint is 9b(K)≥R(K). It holds jointly with the phase-resolved and low-support tests.

| K | First retained degree | R(K) | Distinct blocks required | A free turn at age at least |
|---:|---:|---:|---:|---:|
| 2048 | 33,554,432 | 14,006 | 1,557 | 59,047,937 |
| 4096 | 67,108,864 | 7,862 | 874 | 81,412,097 |
| 6144 | 100,663,296 | 1,718 | 191 | 103,776,257 |
| 6500 | 106,496,000 | 650 | 73 | 107,675,649 |
| 6716 | 110,034,944 | 2 | 1 | 110,034,945 |

The last column puts the occupied blocks in the earliest positions they could have, then uses age≥D+1. Even a clipped cluster still uses the displayed oriented endpoint formulas; any disposable boundary atom may instead be charged in the existing exterior tariff. The K=6716 existence bound uses only positivity of R(K); the age-block calculation is what adds the spatial distribution at smaller cuts.

Relation to [the exact high-row graph](https://github.com/eliottcassidy2000/math/blob/9be703a462fd3a441e60899e0ade55764c436608/research/gilbreath-prime2-phase-register-two-band-graph-rank.md), [the global degree envelope](https://github.com/eliottcassidy2000/math/blob/6ef3479a8d3d07d56a1ca1e4ac2b52bb4900b0d8/research/gilbreath-prime2-single-global-dyadic-carry-charge.md), and [the shared K4 comparison clock](https://github.com/eliottcassidy2000/abstract-structures/blob/510c260f291714c185ed6e010455594b2960ff5b/research/gilbreath-period37-six-frame-shared-rotation.md): avoid paying repeatedly for positions that carry the same underlying coordinate. The present cap counts occupied degree blocks on the oriented physical endpoint sequence, not graph components or residue-chart coincidences.
