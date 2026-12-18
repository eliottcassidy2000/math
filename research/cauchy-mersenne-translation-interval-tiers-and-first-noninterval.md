# Complete low-cost translation tiers on odd Mersenne clocks

In [the physical cut word metric](https://github.com/eliottcassidy2000/math/blob/53ede57adfa48503aa1cb781f41b88e162cdecbb/research/tournament-mersenne-physical-trade-distance-and-translation-price.md), take odd m≥5, N=2^m−1 and h=(m−1)/2. Let a_j=4^j−1 and g_j=min(2j,m−2j), j=1,…,h. A cut S of the cyclic exponent set costs the sum of a_j over crossing pairs of cyclic jump g_j, and translates by the integer with exactly the bits of S. The generators are bijective with the nonzero translations because the full and empty subsets are excluded.

**Result.** The first h positive prices, in strictly increasing order, are

    L_s = 2 Σ_(j=1)^h a_j min(s,g_j),   1≤s≤h.

Each occurs for exactly 2m translations, those whose cyclic binary support is a single interval of length s or m−s. The next price is

    Q = 2L_1 − 2a_(h−1),

also with exactly 2m translations: a pair of bits at the second-heaviest jump, or the complement. That jump is 3 for m≥7 and 2 for m=5. The result deals with the physical seam metric, not simultaneous replacements or the affine quotient.

## Why a cheap multi-cut route cannot intervene

An interval of length s≤h crosses its g-jump at exactly 2 min(s,g) edges. The g_j run through 1,…,h once, so L_s increases strictly. Write A=4^h. The intervals satisfy

    L_s ≤ 2 Σ_(l=0)^(h−1) (2l+1)(4^(h−l)−1)
        < (40/9) A − 2h²
        < 4a_h + 2a_(h−1).

The infinite geometric sum is Σ_(l≥0)(2l+1)/4^l=20/9. The final inequality is (9/2−40/9)A+2h²−6>0 for h≥2.

For a noninterval cut, the nearest-neighbor exponent cycle crosses at least four times. If it crosses at least six times, that already exceeds Q below. If it crosses exactly four times, the second-heaviest jump crosses at least twice: there is no nonconstant invariance under jump 2 at m=5 or jump 3 when 3∤m, and invariance of period three when 3|m forces at least 2m/3≥6 nearest-neighbor crossings. Thus every noninterval cut costs at least 4a_h+2a_(h−1), strictly above the interval prices. This proves anew that L_1 is the minimum cut cost, so every path using two or more cut generators costs at least 2L_1. All interval prices and Q are strictly below 2L_1. No nonsingle cut word can give or undercut a translation at any of these prices.

## The first noninterval cut

The pair of vertices joined by the second-heaviest edge has cut price Q, by subtracting twice their internal edge from two singleton cuts. To compete with that cut, another noninterval must cross the heaviest jump exactly four times: the bound Σ_(j<h) a_j<a_h/3 implies Q<6a_h. It must also cross the second-heaviest jump exactly twice. Otherwise its cost is at least 4a_h+4a_(h−1), greater than Q because Σ_(j<h−1) a_j<a_(h−1)/3.

If the second jump g is coprime to m, exactly two crossings make S an interval in the cyclic order of jump g. Replace S by its complement if needed so s=|S|≤h. In that new order the nearest-neighbor jump becomes the cyclic distance of g⁻¹ mod m. Four crossings give min(s,dist_m(g⁻¹,0))=2. For m≥7 with g=3, the latter distance can be 2 only at m=7 (since 3·2≡±1 mod m). At m=5 already h=2. Thus s=2 except possibly s=3 at m=7. There the remaining jump, of size two, has distance three in the g=3 order and hence crosses six times for s=3 rather than four for the pair. Its positive weight excludes equality.

If 3|m, the jump-three graph is three cycles. Exactly two crossings mean that one cycle contains a proper interval of selected sites and the other two cycles are full or empty. If one of the latter is full and one empty, there are exactly 2m/3≥6 nearest-neighbor crossings, counting between the three residue classes modulo three. Otherwise take complements to make both empty. Then each selected site has both nearest neighbors outside S, so four crossings force exactly two selected sites, consecutive in the jump-three order.

This classifies every minimizer. All specified subsets are distinct, and an undirected nonzero jump on an odd m-cycle supplies m distinct two-element subsets. The first h levels each similarly count m placements at each of two complementary lengths.

## Exact finite checks and archive connections

I ran Dijkstra over all cut generators for m=5,7,9,11. The interval levels and first noninterval cost were, respectively:

| m | interval levels | first noninterval |
|---:|---|---:|
| 5 | 36,42 | 66 |
| 7 | 162,198,228 | 294 |
| 9 | 672,834,990,1020 | 1218 |
| 11 | 2718,3390,4056,4212,4338 | 4926 |

The [physical trade formula](https://github.com/eliottcassidy2000/math/blob/53ede57adfa48503aa1cb781f41b88e162cdecbb/research/tournament-mersenne-physical-trade-distance-and-translation-price.md) shows that a generic binary support can lose to two smaller cut moves, so the exclusion of multi-cut competitors is essential. The [half-open interval inverse](https://github.com/eliottcassidy2000/math/blob/943903ca8541cafc2fcfad46ebd7623aa7b8702f/research/cauchy-odd-mersenne-every-rainbow-leave-cyclic-interval-proof.md) marks an interval in site space, while here the intervals are in **exponent space**. The [marked seam holonomy](https://github.com/eliottcassidy2000/math/blob/f18a2fa7525698db5e82b69ead2624a1882401c5/research/littlewood-mersenne-unmarked-seam-holonomy.md) records whether any translation is possible at a trade cap; the present theorem quantifies the first distinct positive costs when the physical seam is kept.
