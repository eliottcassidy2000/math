# Every translation below two cheapest cuts on an odd Mersenne clock

Extend the [interval and first disconnected tier](https://github.com/eliottcassidy2000/math/blob/f2676a6b08fb0a44b6e7083baf92e689d7e33d28/research/cauchy-mersenne-translation-interval-tiers-and-first-noninterval.md) in the [physical translation metric](https://github.com/eliottcassidy2000/math/blob/53ede57adfa48503aa1cb781f41b88e162cdecbb/research/tournament-mersenne-physical-trade-distance-and-translation-price.md). Set m odd, m≥9, h=(m−1)/2, N=2^m−1, a_j=4^j−1, and L=2Σa_j, the cheapest nonzero generator. The exact translations of price **strictly below 2L** are:

- all cyclic binary intervals and their complements, with the existing h prices;
- all two-site supports and their complements, with prices 2L−2a_j for j=1,…,h−1 (the nearest-neighbor pair is already an interval).

Thus there are exactly 2m(m−2) nonzero displacements below the threshold and 2m at each of the m−2 distinct prices. There is **no** displacement at price exactly 2L. This concerns the physical seam metric, not the Hamming distance between packing representatives. For comparison the 127-site clock (m=7) has an additional 300-price tier below twice 162, so the m≥9 cutoff matters.

## Four walls suffice to exclude everything else

Write c_g for the number of changes at cyclic stride g. The heaviest weights a_h,a_(h−1),a_(h−2) are on jumps 1,3,5 (cyclically read). A disconnected support with cost at most 2L must have exactly four changes at stride 1: six already costs 6a_h>2L. Its stride-three count is at most four, since 4a_h+6a_(h−1)>2L by the geometric tail estimate Σ_(j<h−1) a_j<a_(h−1)/3.

Order the four nearest-neighbor change positions around the circle and write their four positive cyclic gaps. Let n_1,n_2 be the counts of gaps one and two, and let t count consecutive pairs of one-gaps. A stride-three change is the XOR of three consecutive nearest-neighbor change bits. Counting singleton contributions, pair overlaps, and triple overlaps gives
```
c_3 = 12 − 4 n_1 − 2 n_2 + 2 t.
```
Adjacent marked walls appear together in two windows, walls at distance two in one, and a run of three consecutive walls gives the net correction +2 on top of the adjacent pairs. Because m≥9, these are all the terms.

Opposite one-gaps already mean two singleton runs of the same color, i.e. a pair of sites or the complement. Outside that case c_3≤4 forces exactly one of the following:
1. Two adjacent one-gaps, one two-gap, and the remaining gap m−4.
2. One one-gap, two two-gaps, and the remaining gap m−5.

Indeed with no one-gap all gaps would need to be two (m=8). With one one-gap at least two two-gaps are required and three would give m=7. Two adjacent one-gaps contribute t=1, forcing a two-gap. At least three one-gaps include opposite ones. In both displayed cases c_3=4. Up to translation, complement, and reflection, their supports are {0,2,3}, {0,3,4}, and {0,1,3,4}, obtained by reading alternating gaps as occupied intervals.

For m≥11 these representatives lie in [0,4], so they do not intersect their stride-five shifts in either direction. Hence c_5≥6, and
```
4a_h + 4a_(h−1) + 6a_(h−2) > 4 Σ a_j = 2L
```
by the same geometric estimate on the remaining weights. At m=9 the only representative still at c_5=4 is {0,3,4}. It has c_7=6 and no lower jump to offset that excess, so it is strictly above the threshold too. This proves the classification for single cuts (and no single cut ties 2L). The two-site prices follow by subtracting twice the weight of the internal pair from the two singleton cuts.

Every route using at least two cuts costs at least 2L. An equality would need exactly two cheapest generators, each a signed singleton displacement. Two equal-sign powers add to a two-site support or a single carried bit; opposite signs differ by a cyclic binary interval or cancel. Each case already has a strictly cheaper single cut unless the displacement is zero. Thus no route produces a new translation at 2L.

Directly computing every cut value for m=9,11,13,15,17 verifies the classification, with 126, 198, 286, 390, 510 nonzero displacements below the threshold. No shortest-path enumeration is needed there.
